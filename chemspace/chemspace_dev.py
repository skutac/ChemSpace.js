import argparse
import copy
import csv
import os
import re
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import requests
import simplejson as json
from scipy import sparse
from scipy.sparse.linalg import cg
from scipy.spatial import Delaunay, distance
from sklearn import decomposition, manifold, metrics, preprocessing
from sklearn.utils import check_random_state
from sklearn.impute import SimpleImputer

try:
    from openTSNE import TSNE
except Exception as e:
    print(e)

try:
    from umap import UMAP
    from umap.umap_ import nearest_neighbors
except Exception as e:
    print(e)

try:
    import pygraphviz as pgv
except Exception as e:
    print(e)

try:
    from flodr import FloDR
except Exception as e:
    print(e)

import tempfile
import igraph
import jsmin
import rdkit
from rdkit import Chem, DataStructs, Geometry
from rdkit.Chem import (
    QED,
    AllChem,
    Crippen,
    Descriptors,
    Draw,
    Lipinski,
    Scaffolds,
    TemplateAlign,
    rdFingerprintGenerator,
    rdMolDescriptors,
)
from rdkit.Chem.Scaffolds import MurckoScaffold
from rdkit.DataStructs import cDataStructs

PROPS_ORDER = [
    "mw",
    "hba",
    "hbd",
    "rb",
    "rc",
    "arc",
    "hc",
    "logp",
    "tpsa",
    "fcsp3",
    "ncc",
    "qed",
]

PROP2FNC = {
    "mw": Descriptors.MolWt,
    "hba": Lipinski.NumHAcceptors,
    "hbd": Lipinski.NumHDonors,
    "rb": Lipinski.NumRotatableBonds,
    "rc": Lipinski.RingCount,
    "hc": rdMolDescriptors.CalcNumHeteroatoms,
    "arc": Lipinski.NumAromaticRings,
    "logp": Crippen.MolLogP,
    "tpsa": rdMolDescriptors.CalcTPSA,
    "fcsp3": rdMolDescriptors.CalcFractionCSP3,
    "ncc": lambda m: len(Chem.FindMolChiralCenters(m, includeUnassigned=True)),
    "qed": QED.default,
}

PROP2LABEL = {
    "mw": "Molecular weight",
    "hba": "H-bond acceptors",
    "hbd": "H-bond donors",
    "rb": "Rotatable bonds",
    "rc": "Rings",
    "arc": "Aromatic rings",
    "hc": "Heteroatoms",
    "logp": "cLogP",
    "tpsa": "TPSA",
    "fcsp3": "Fraction of csp3",
    "ncc": "Chiral centers",
    "qed": "QED",
}

class _FuncFingerprintGenerator:
    """Adapter giving plain RDKit fingerprint functions the
    rdFingerprintGenerator-style .GetFingerprint(mol) interface used below."""

    def __init__(self, func):
        self._func = func

    def GetFingerprint(self, mol):
        return self._func(mol)


FP2FNC = {
    # fixed: a plain lambda has no .GetFingerprint() and crashed when
    # the MACCS fingerprint was selected
    "maccs": _FuncFingerprintGenerator(AllChem.GetMACCSKeysFingerprint),
    "torsion": rdFingerprintGenerator.GetTopologicalTorsionGenerator(fpSize=1024),
    "atompairs": rdFingerprintGenerator.GetAtomPairGenerator(fpSize=1024),
    "ecfp4": rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024),
    "ecfp6": rdFingerprintGenerator.GetMorganGenerator(radius=3, fpSize=1024),
    "fcfp4": rdFingerprintGenerator.GetMorganGenerator(
        radius=2,
        fpSize=1024,
        atomInvariantsGenerator=rdFingerprintGenerator.GetMorganFeatureAtomInvGen(),
    ),
    "fcfp6": rdFingerprintGenerator.GetMorganGenerator(
        radius=3,
        fpSize=1024,
        atomInvariantsGenerator=rdFingerprintGenerator.GetMorganFeatureAtomInvGen(),
    ),
}

METHODS = {
    "none": {"dm": False, "edges": False, "label": None, "dim_label": None},
    "pca": {
        "dm": False,
        "edges": False,
        "label": "Principal Components Analysis",
        "dim_label": "PCA",
    },
    "mds": {
        "dm": False,
        "edges": False,
        "label": "Multi-dimensional Scaling",
        "dim_label": "MDS",
    },
    "umap": {"dm": False, "edges": False, "label": "UMAP", "dim_label": "UMAP"},
    "flodr": {"dm": False, "edges": False, "label": "FloDR", "dim_label": "FloDR"},
    "tsne": {"dm": False, "edges": False, "label": "t-SNE", "dim_label": "t-SNE"},
    "multicore_tsne": {
        "dm": False,
        "edges": False,
        "label": "t-SNE",
        "dim_label": "t-SNE",
    },
    "csn": {
        "dm": True,
        "edges": True,
        "label": "Chemical Space Network",
        "dim_label": "CSN",
    },
    "csn_scaffolds": {
        "dm": True,
        "edges": True,
        "label": "Scaffold Chemical Space Network",
        "dim_label": "Scaffold CSN",
    },
    "nn": {
        "dm": True,
        "edges": False,
        "label": "Nearest Neighbours",
        "dim_label": "NN",
    },
    "mst": {
        "dm": False,
        "edges": True,
        "label": "Minimum Spanning Tree",
        "dim_label": "MST",
    },
    "mst_scaffolds": {
        "dm": False,
        "edges": True,
        "label": "Minimum Scaffold Spanning Tree",
        "dim_label": "Scaffold MST",
    },
}

# methods that lay out compounds together with scaffold pseudo-points
SCAFFOLD_METHODS = ["csn_scaffolds", "mst_scaffolds"]

# real-valued metrics supported by both NN-Descent (kNN graph) and
# scipy.spatial.distance.cdist (component bridging) for MST on dense data
DENSE_MST_METRICS = [
    "euclidean",
    "manhattan",
    "chebyshev",
    "cosine",
    "correlation",
    "braycurtis",
    "canberra",
]

AVAILABLE_METRICS = [
    "Tanimoto",
    "Dice",
    "Cosine",
    "Sokal",
    "Russel",
    "RogotGoldberg",
    "AllBit",
    "Kulczynski",
    "McConnaughey",
    "Asymmetric",
    "BraunBlanquet",
]

DATA_KEYS = {
    "default": {},
    "compressed": {
        "features": "f",
        "object_ids": "o",
        "smiles": "s",
        "label": "l",
        "links": "ls",
    },
}


def _pcp_worker(item):
    """Worker function to compute physico-chemical properties for one molecule."""
    index, rdmol, props_order = item
    try:
        pcps = [round(PROP2FNC[prop](rdmol), 2) for prop in props_order]
    except Exception:
        pcps = [None for _ in props_order]
    return index, pcps


def _scaffold_worker(item):
    """Worker function to compute the Murcko scaffold SMILES for one molecule."""
    index, rdmol = item

    try:
        scaffold = Scaffolds.MurckoScaffold.GetScaffoldForMol(rdmol)
        scaffold_smiles = Chem.MolToSmiles(scaffold, isomericSmiles=False)
    except Exception as e:
        print(e)
        scaffold_smiles = ""

    return index, scaffold_smiles


def _cg(A, b, x0, maxiter):
    try:  # scipy >= 1.12
        return cg(A, b, x0=x0, rtol=1e-2, maxiter=maxiter)[0]
    except TypeError:
        return cg(A, b, x0=x0, tol=1e-2, maxiter=maxiter)[0]


def triangle_smoothing(pos, edges, maxit=50, tol=1e-3, power=0.5):
    """Python port of Graphviz sfdp `smoothing=triangle` (TriangleSmoother).

    Stress majorization over the union of the graph edges and the Delaunay
    triangulation of the current positions. The target length of each edge
    is its current length ** power (globally rescaled), so long gaps shrink and
    tight clumps expand, which evens out the node density.
    """
    x = np.asarray(pos, dtype=float)
    n = len(x)
    if n <= 2:
        return x
    pairs = set()
    if n >= 3:
        try:
            for s in Delaunay(x).simplices:
                for a, b in ((s[0], s[1]), (s[1], s[2]), (s[0], s[2])):
                    pairs.add((min(a, b), max(a, b)))
        except Exception:
            pass  # collinear points etc.
    for a, b in edges:
        if a != b:
            pairs.add((min(a, b), max(a, b)))
    I, J = np.array(sorted(pairs)).T
    dist = np.maximum(np.linalg.norm(x[I] - x[J], axis=1), 1e-8)
    t = dist ** power
    w = 1.0 / t**2
    t *= (w * t * dist).sum() / (w * t * t).sum()  # keep overall scale
    w = 1.0 / t**2

    def laplacian(vals):
        M = sparse.coo_matrix((np.r_[-vals, -vals], (np.r_[I, J], np.r_[J, I])), shape=(n, n)).tocsr()
        return M - sparse.diags(np.asarray(M.sum(axis=1)).ravel())

    Lw = laplacian(w) + sparse.identity(n) * 1e-9 * w.mean()
    for _ in range(maxit):
        cur = np.maximum(np.linalg.norm(x[I] - x[J], axis=1), 1e-8)
        rhs = laplacian(w * t / cur) @ x
        y = np.column_stack([_cg(Lw, rhs[:, k], x[:, k], max(10, int(np.sqrt(n)))) for k in range(x.shape[1])])
        y += x.mean(axis=0) - y.mean(axis=0)
        diff = np.linalg.norm(y - x) / max(np.linalg.norm(x), 1e-12)
        x = y
        if diff < tol:
            break
    return x


def sfdp_layout_mst(igraph_graph, smoothing=True, smoothing_power=0.5):
    """
    Compute a layout for an MST using Graphviz's sfdp.

    Graphviz's own ``smoothing=triangle`` only works in builds linked against
    GTS and is silently skipped otherwise, leaving dense clumps. The same
    post-processing is therefore done in Python (:func:`triangle_smoothing`),
    so the result does not depend on how Graphviz was built.

    Parameters
    ----------
    igraph_graph : igraph.Graph
        The MST graph.
    smoothing : bool
        Apply triangle smoothing to spread the nodes evenly.
    smoothing_power : float
        Exponent of the smoothing target lengths; lower values spread
        clumps more strongly (0.6 is Graphviz's constant, 0.5 matches its
        visual result most closely).

    Returns
    -------
    dict
        Dictionary mapping vertex index -> (x, y) coordinates.
    """
    coords = {}

    with tempfile.NamedTemporaryFile(suffix=".dot") as tmpfile:
        igraph_graph.write_dot(tmpfile.name)
        print("Calculating sfdp (MST) layout...")

        A = pgv.AGraph(tmpfile.name)
        # no Graphviz smoothing (done below) and no edge routing (only node
        # positions are used)
        A.graph_attr.pop("smoothing", None)
        A.graph_attr.pop("splines", None)

        print("Computing layout...")
        A.layout(prog="sfdp")

        for node in A.nodes():
            if "pos" not in node.attr:
                continue
            x, y = map(float, node.attr["pos"].split(","))
            coords[int(node)] = (x, y)

    if smoothing and len(coords) > 2:
        print("Triangle smoothing...")
        keys = list(coords.keys())
        key2row = {k: i for i, k in enumerate(keys)}
        edges = [
            (key2row[u], key2row[v])
            for u, v in igraph_graph.get_edgelist()
            if u in key2row and v in key2row
        ]
        smoothed = triangle_smoothing([coords[k] for k in keys], edges, power=smoothing_power)
        coords = {k: (float(smoothed[i][0]), float(smoothed[i][1])) for i, k in enumerate(keys)}

    print("Layout done...")
    return coords


class ChemSpace:
    def __init__(
        self,
        category_field=False,
        category_field_delimiter=False,
        label_field=False,
        compound_structure_field=False,
        write_structures=True,
        fp="ecfp4",
        fingerprint_field=False,
        metric="Tanimoto",
        pcp=False,
        compressed_data_format=False,
        round_values=False,
        data_as_features=True,
        n_jobs=1,
        keep_unparsable_structures=False,
    ):
        self.category_field = category_field
        self.category_field_delimiter = category_field_delimiter
        self.label_field = label_field
        self.compound_structure_field = compound_structure_field
        self.write_structures = write_structures
        self.fp = fp
        self.fingerprint_field = fingerprint_field
        self.metric = metric
        self.pcp = pcp
        self.sdf = False
        self.round_values = round_values
        self.data_as_features = data_as_features
        self.keep_unparsable_structures = keep_unparsable_structures
        self.n_jobs = n_jobs
        self.KEYS = (
            DATA_KEYS["default"]
            if not compressed_data_format
            else DATA_KEYS["compressed"]
        )

        # if self.metric not in AVAILABLE_METRICS:
        #     raise Exception("Metric '{}' not found in available similarity metrics: {}".format(self.metric, AVAILABLE_METRICS))

        self.index2rdmol = {}
        self.index2fpobj = {}

    def read_file(
        self,
        filename,
        delimiter=",",
        header=False,
        missing_values=False,
        remove_columns=False,
    ):
        ext = filename.split(".")[-1].lower()

        if ext in ["csv", "sdf"]:
            if ext == "csv":
                self.read_csv(
                    filename, delimiter, header, missing_values, remove_columns
                )
            else:
                self.read_sdf(filename)
        else:
            raise Exception(
                f"Input file must be of type: csv, sdf. Input file: {filename}"
            )

    def read_csv(
        self,
        filename,
        delimiter=",",
        header=False,
        missing_values=False,
        remove_columns=False,
    ):
        """Reads data from the CSV file"""
        print("Reading file: {}".format(filename))

        self.filename = filename
        with open(self.filename, "r") as input_file:
            reader = csv.reader(input_file, delimiter=delimiter)
            rows = [row for row in reader]

        self.read_data(rows, header, missing_values, remove_columns)

    def read_sdf(self, filename):
        """Reads data from a sdf file"""
        print("Reading file: {}".format(filename))
        self.sdf = True
        self.header = False
        self.data = []
        self.filename = filename
        self.index2rdmol = {}
        self.index2fpobj = {}
        self.index2props = {}
        self.index2category = {}
        self.index2label = {}
        self.index2id = {}

        molsupplier = Chem.SDMolSupplier(str(filename))
        not_parsed = []
        mi = 0

        for index, m in enumerate(molsupplier):
            try:
                Chem.SanitizeMol(m)
                self.index2rdmol[mi] = m
                self.index2fpobj[mi] = FP2FNC[self.fp].GetFingerprint(m)
                self.index2props[mi] = m.GetPropsAsDict()
                self.index2id[mi] = mi
                mi += 1

            except Exception as e:
                print(e)
                not_parsed.append(index)

        self.index_order = list(self.index2rdmol.keys())
        self.index_order.sort()
        self.index2row = {i: [] for i in self.index_order}
        self.data = list(self.index2row.values())

        if (
            self.label_field is not False
            and self.label_field in self.index2props[self.index_order[0]]
        ):
            self.index2label = {
                i: self.index2props[i].get(self.label_field) for i in self.index_order
            }
            self.index2label = {
                key: val if val not in [None, ""] else self.index2id[key]
                for key, val in self.index2label.items()
            }

        if (
            self.category_field is not False
            and self.category_field in self.index2props[self.index_order[0]]
        ):
            self.index2category = {
                i: self.index2props[i].get(self.category_field)
                for i in self.index_order
            }

        self._create_chemspace_format()

    def add_compounds_from_file(self, filename, delimiter=","):
        print("Reading compounds: {}".format(filename))
        self.filename = filename

        with open(self.filename, "r") as input_file:
            reader = csv.reader(input_file, delimiter=delimiter)
            rows = [row for row in reader]

        self.add_compounds(rows)

    def add_category(self, category):
        if not "categories" in self.chemical_space:
            self.chemical_space["categories"] = []

        self.chemical_space["categories"].append(category)

    def add_smiles(self, id2smiles):
        """Reads data in a form of list of lists (tuples)"""
        self.chemical_space["compounds"] = {}

        for key, value in self.chemical_space["points"].items():
            for i in value[self.KEYS.get("object_ids", "object_ids")]:
                if i in id2smiles:
                    self.chemical_space["compounds"][key] = {
                        self.KEYS.get("smiles", "smiles"): id2smiles[i]
                    }

    def read_data(self, rows, header=False, missing_values=False, remove_columns=False):
        """Reads data in a form of list of lists (tuples)"""
        self.header = header
        self.missing_values = missing_values if missing_values is not False else []
        data_start = 0

        self.data = rows
        self.index2id = {}
        self.index2row = {}
        self.index2compound = {}
        self.index2label = {}
        self.index2category = {}

        if self.header:
            self.header = self.data[0]
            self.data = self.data[1:]

        self.index2id = {i: row[0] for i, row in enumerate(self.data)}

        if self.header:
            if remove_columns is not False and len(remove_columns) > 0:
                for col in remove_columns:
                    self._remove_field(col)

            if (
                self.compound_structure_field
                and self.compound_structure_field in self.header
            ):
                print("Extracting structure field")
                self.index2compound = self._extract_field(self.compound_structure_field)
                self._read_compounds()

            if self.label_field and self.label_field in self.header:
                print("Extracting label field")
                self.index2label = self._extract_field(self.label_field)
                self.index2label = {
                    key: val
                    if not self.index2label.get(key, False)
                    else self.index2label[key]
                    for key, val in self.index2id.items()
                }

            if self.category_field and self.category_field in self.header:
                print("Extracting category field")
                self.index2category = self._extract_field(self.category_field)

            if self.fingerprint_field and self.fingerprint_field in self.header:
                self.index2fp = self._extract_field(self.fingerprint_field)
                self.index2fpobj = {}

                for index, fp in self.index2fp.items():
                    self.index2fpobj[index] = self._get_bitvect_for_fp(fp)

            # remove ID field
            self.header.pop(0)

        if self.round_values is not False:
            self.index2row = {
                i: [
                    round(float(v), self.round_values)
                    if v not in ["", None, "None", *self.missing_values]
                    else None
                    for v in row[1:]
                ]
                for i, row in enumerate(self.data)
            }
        else:
            self.index2row = {
                i: [
                    float(v)
                    if v not in ["", None, "None", *self.missing_values]
                    else None
                    for v in row[1:]
                ]
                for i, row in enumerate(self.data)
            }

        if len(self.index2rdmol) > 0 and not self.keep_unparsable_structures:
            self.index_order = list(self.index2rdmol.keys())
            self.index_order.sort()
        else:
            self.index_order = [i for i, row in enumerate(self.data)]

        self.original_data = copy.deepcopy(list(self.index2row.values()))
        self.data = [self.index2row[i] for i in self.index_order]

        if self.missing_values is not False and len(self.data[0]) > 0:
            self.data, self.missing_values_indexes = self._impute_missing_values(
                self.data
            )

        self._create_chemspace_format()

    def _read_compounds(self):
        empty = Chem.MolFromSmiles("")
        empty_fp = FP2FNC[self.fp].GetFingerprint(empty)

        for i, smi in self.index2compound.items():
            try:
                rdmol = Chem.MolFromSmiles(smi)

                if rdmol is not None:
                    self.index2rdmol[i] = rdmol
                    self.index2fpobj[i] = FP2FNC[self.fp].GetFingerprint(rdmol)
                    # FP2FNC[self.fp](rdmol)
                else:
                    self.index2rdmol[i] = empty
                    self.index2fpobj[i] = empty_fp

            except Exception as e:
                self.index2rdmol[i] = empty
                self.index2fpobj[i] = empty_fp
                print(e)

    def _remove_field(self, field):
        if field in self.header:
            index = self.header.index(field)

            if index is not False:
                self.header.pop(index)

                for i, row in enumerate(self.data):
                    self.data[i].pop(index)

    def _extract_field(self, field):
        index2value = {}

        if field in self.header:
            index = self.header.index(field)

            if index is not False:
                self.header.pop(index)

                for i, row in enumerate(self.data):
                    if row[index] not in [None, "", False]:
                        index2value[i] = row[index]
                    self.data[i].pop(index)

        return index2value

    def _impute_missing_values(self, data):
        datatype2impute = {
            "numeric": {"strategy": "mean", "value": lambda x: round(float(value), 3)},
            "binary": {"strategy": "most_frequent", "value": lambda x: int(value)},
        }

        missing_values_indexes = []

        for i, row in enumerate(self.data):
            missing_values_indexes.append(
                [j for j, v in enumerate(row) if v in self.missing_values]
            )

            for j, value in enumerate(row):
                if value == self.missing_values:
                    data[i][j] = np.nan

        imputer = SimpleImputer(
            missing_values=np.nan,
            strategy=datatype2impute["numeric"]["strategy"],
            keep_empty_features=True,
        )
        # error when using median strategy - minus one dimension in imputed data... omg
        imputed_data = [list(row) for row in imputer.fit_transform(self.data)]
        # imputed_data = [[datatype2impute["numeric"]["value"](value) for value in row] for row in imputed_data]
        return imputed_data, missing_values_indexes

    def _return_missing_values(self, data, missing_values_indexes):
        for i, indexes in enumerate(missing_values_indexes):
            if indexes:
                for index in indexes:
                    data[i][index] = None

        return data

    def _create_chemspace_format(self):
        self.chemical_space = {"points": {}}

        for index in self.index_order:
            self.chemical_space["points"][index] = {
                self.KEYS.get("object_ids", "object_ids"): [str(self.index2id[index])]
            }

        if len(self.index2category):
            self._parse_categories()

        if len(self.index2label):
            for index in self.index_order:
                self.chemical_space["points"][index][
                    self.KEYS.get("label", "label")
                ] = self.index2label[index]

        if self.data_as_features:
            for index in self.index_order:
                self.chemical_space["points"][index][
                    self.KEYS.get("features", "features")
                ] = copy.copy(self.index2row[index])

        else:
            for index in self.index_order:
                self.chemical_space["points"][index][
                    self.KEYS.get("features", "features")
                ] = []

        if self.header and self.data_as_features:
            current_header = self.chemical_space.get("feature_names", [])
            current_header.extend(self.header)
            self.chemical_space["feature_names"] = current_header

        if len(self.index2rdmol) and self.write_structures:
            self.chemical_space["compounds"] = {}

            for index, rdmol in self.index2rdmol.items():
                if rdmol is not None:
                    self.chemical_space["compounds"][self.index2id[index]] = {
                        self.KEYS.get("smiles", "smiles"): Chem.MolToSmiles(rdmol, True)
                    }

    def _parse_categories(self):
        category2ids = {}

        for index, category in self.index2category.items():
            if self.category_field_delimiter is False:
                categories = [category]
            else:
                categories = [
                    c.strip()
                    for c in category.split(self.category_field_delimiter)
                    if c.strip() != ""
                ]

            for c in categories:
                if c in category2ids:
                    category2ids[c].add(self.index2id[index])
                else:
                    category2ids[c] = {self.index2id[index]}

        if "categories" not in self.chemical_space:
            self.chemical_space["categories"] = []

        for c, ids in category2ids.items():
            self.chemical_space["categories"].append(
                {self.KEYS.get("label", "label"): c, "objects": list(ids)}
            )

        uncategorized = {
            i for index, i in self.index2id.items() if index not in self.index2category
        }

        if uncategorized:
            self.chemical_space["categories"].append(
                {
                    self.KEYS.get("label", "label"): "other",
                    "objects": list(uncategorized),
                }
            )

    def add_paths(self, paths):
        if not self.chemical_space.get("paths", False):
            self.chemical_space["paths"] = []

        self.chemical_space["paths"].extend(paths)

    def add_paths_from_file(self):
        pass

    def add_physico_chemical_properties(self, show_progress=True):
        print(
            f"Calculating physico-chemical properties: {len(self.index2rdmol)} compounds"
        )
        self.pcp = True

        if not len(self.index2rdmol):
            return

        count = len(self.index2rdmol)
        id2pcp = {}

        with ProcessPoolExecutor(max_workers=self.n_jobs) as executor:
            futures = [
                executor.submit(_pcp_worker, (index, rdmol, PROPS_ORDER))
                for index, rdmol in self.index2rdmol.items()
            ]

            if show_progress:
                from tqdm import tqdm

                futures_iter = tqdm(as_completed(futures), total=len(futures))
            else:
                futures_iter = as_completed(futures)

            for i, fut in enumerate(futures_iter, start=1):
                index, pcps = fut.result()
                id2pcp[index] = pcps

                if not show_progress and (i % 100 == 0 or i == count):
                    print(f"{i}/{count}")

        # Fill missing values
        empty = [None for _ in PROP2LABEL]

        # Attach results to self.chemical_space
        for index in self.index_order:
            pcps = id2pcp.get(index, empty)
            self.chemical_space["points"][index][
                self.KEYS.get("features", "features")
            ].extend(pcps)

        # Update headers
        current_header = self.chemical_space.get("feature_names", [])
        current_header.extend([PROP2LABEL[prop] for prop in PROPS_ORDER])
        self.chemical_space["feature_names"] = current_header

    def normalize_data(self, feature_range=(0, 1)):
        """Normalizes data to a scale from 0 to 1."""
        print("Data normalization (scale): {}".format(feature_range))

        min_max_scaler = preprocessing.MinMaxScaler(feature_range)
        self.data = min_max_scaler.fit_transform(self.data)
        self.data = [[round(v, 3) for v in row] for row in self.data]

    def _calculate_distance_matrix(
        self, index_order=None, index2order=None, method=None
    ):
        start = time.time()
        if index_order is None:
            index_order = self.index_order

        if index2order is None:
            index2order = {x: i for i, x in enumerate(self.index_order)}

        print("\nCalculating distance matrix: {} compounds".format(len(index_order)))

        fps = np.array([self.index2fpobj[index].ToList() for index in index_order])
        self.dist_matrix = metrics.pairwise_distances(
            fps, metric=self.metric, n_jobs=self.n_jobs
        )
        end = time.time()
        print("DM SKLEARN:", end - start)

    def _get_edges(
        self,
        similarity_threshold=0.7,
        knn=2,
        index_order=None,
        index2order=None,
        method=None,
    ):
        start = time.time()
        self.edges = []
        self.edges_weights = []
        self.index2edges = defaultdict(dict)

        if knn is None:
            knn = 0

        if index_order is None:
            index_order = self.index_order

        if index2order is None:
            index2order = {x: i for i, x in enumerate(index_order)}

        count = len(index_order)
        print(
            f"\nCalculating edges [similarity threshold={similarity_threshold}, knn={knn}]: {count} compounds"
        )
        # print("DM INDEXES MATCH", len(index_order) == len(self.dist_matrix))
        self.dist_matrix = 1 - self.dist_matrix
        dims = len(self.dist_matrix)

        if similarity_threshold == 0 and knn == 0:
            print("Get all edges...")

            for i, index in enumerate(index_order, 0):
                if i % 100 == 0:
                    print("{}/{}".format(i, count))

                if i == dims - 1:
                    break

                self.edges.extend(
                    [
                        (index2order[index], index2order[idx])
                        for idx in index_order[i + 1 :]
                    ]
                )
                self.edges_weights.extend(
                    [
                        self.dist_matrix[i][j]
                        for j, idx in enumerate(index_order[i + 1 :], i + 1)
                    ]
                )

        elif knn == 0:
            for i, index in enumerate(index_order, 0):
                if i % 100 == 0:
                    print("{}/{}".format(i, count))

                if i == dims - 1:
                    break

                for j, idx in enumerate(index_order[i + 1 :], i + 1):
                    sim = self.dist_matrix[i][j]

                    if sim >= similarity_threshold:
                        self.edges.append((index2order[index], index2order[idx]))
                        self.edges_weights.append(sim)

        else:
            index2edges = defaultdict(list)
            for i, index in enumerate(index_order, 0):
                if i % 100 == 0:
                    print("{}/{}".format(i, count))

                if i == dims - 1:
                    break

                for j, idx in enumerate(index_order[i + 1 :], i + 1):
                    sim = self.dist_matrix[i][j]

                    if sim >= similarity_threshold:
                        index2edges[index2order[index]].append((index2order[idx], sim))
                        index2edges[index2order[idx]].append((index2order[index], sim))

            for index, edges in index2edges.items():
                edges.sort(key=lambda x: x[1])

                self.edges.extend([(index, x[0]) for x in edges[-knn:]])
                self.edges_weights.extend([x[1] for x in edges[-knn:]])

        end = time.time()
        print("GET EDGES:", end - start)
        print("EDGES: {}".format(len(self.edges)))

    def _convert_fps_to_bitvects(self, fps):
        self.index2fpobj = {}
        for i, fp in enumerate(fps):
            self.index2fpobj[i] = self._get_bitvect_for_fp(fp)

    def _get_bitvect_for_fp(self, fp):
        if type(fp) is list and len(fp) == 1:
            fp = fp[0]
        bitvect = cDataStructs.ExplicitBitVect(len(fp))
        on_indexes = [i for i, b in enumerate(fp) if int(b) == 1]
        bitvect.SetBitsFromList(on_indexes)
        return bitvect

    def _pca(self, data, **kwargs):
        # data = self.pca50 if self.pca50 is not None else self._pca50(data)
        # coords = pca.fit_transform(data)
        return self.pca50 if self.pca50 is not None else self._pca50(data)

    def _mds(self, data, **kwargs):
        # sklearn implementation
        mds = manifold.MDS(n_components=2, dissimilarity="precomputed")
        coords = mds.fit_transform(data)
        return coords

    def _fa(self, data, **kwargs):
        fa = decomposition.FactorAnalysis(n_components=2)
        coords = fa.fit_transform(data)
        return coords

    def _isomap(self, data, **kwargs):
        isomap = manifold.Isomap(n_neighbors=200, n_components=2)
        coords = isomap.fit_transform(data)
        return coords

    def _tsne(self, data, **kwargs):
        data = self.pca50 if self.pca50 is not None else self._pca50(data)

        tsne = TSNE(
            perplexity=30,
            metric="euclidean",
            n_jobs=self.n_jobs,
            random_state=42,
            verbose=True,
        )
        coords = tsne.fit(data)
        coords = [[float(x[0]), float(x[1])] for x in coords]
        return coords

    def _pca50(self, data):
        n_components = min(50, len(data), len(data[0]))
        print(f"Calculating PCA [{n_components} components]...")
        pca = decomposition.PCA(
            n_components=n_components, svd_solver="full"
        )
        self.pca50 = pca.fit_transform(data)
        return self.pca50

    def _umap50(self, data=None):
        print("Calculating UMAP [50 components]...")
        if data is None:
            data = self.pca50 if self.pca50 is not None else self._pca50(data)

        umap = UMAP(
            n_components=50 if len(data) > 50 else int(len(data) / 2),
            n_neighbors=30 if len(data) > 30 else len(data),
            min_dist=0.1,
            metric="euclidean",
        )
        self.umap50 = umap.fit_transform(data)
        return self.umap50

    def _umap(self, data, **kwargs):
        data = self.pca50 if self.pca50 is not None else self._pca50(data)

        # umap = UMAP(n_neighbors=20, min_dist=1, metric="jaccard")
        umap = UMAP(n_neighbors=30, min_dist=1, metric="euclidean")
        coords = umap.fit_transform(data)
        coords = [
            [float(x[0]), float(x[1])] if not np.isnan(x[0]) else [0, 0] for x in coords
        ]
        print("UMAP calculated...")
        return coords

    def _flodr(self, data, **kwargs):
        data = self.pca50 if self.pca50 is not None else self._pca50(data)

        # umap = UMAP(n_neighbors=20, min_dist=1, metric="jaccard")
        flodr = FloDR(w=2.0, random_state=0, density=False, device="cpu").fit(data)
        coords = [
            [float(x[0]), float(x[1])] if not np.isnan(x[0]) else [0, 0] for x in flodr.embedding_
        ]
        print("FloDR calculated...")
        return coords

    def _csn(self, data, **kwargs):
        g = igraph.Graph(len(self.index_order))
        g.add_edges(self.edges)
        # layout = g.layout_fruchterman_reingold(weights=self.edges_weights if kwargs["weights"] else None)
        # coords = layout.coords
        coords = sfdp_layout_mst(g)

        for i, e in enumerate(self.edges):
            self.index2edges[e[0]][e[1]] = round(self.edges_weights[i], 2)

        return coords

    def _csn_scaffolds(self, data, **kwargs):
        g = igraph.Graph(len(self.index_order))
        edges = copy.copy(self.edges)
        edges.extend(self.scaffold_edges)
        g.add_edges(edges)

        edges_weights = copy.copy(self.edges_weights)
        edges_weights.extend(self.scaffold_edges_weights)

        coords = sfdp_layout_mst(g)
        # layout = g.layout_fruchterman_reingold(weights=edges_weights if kwargs["weights"] else None)
        # coords = layout.coords

        for i, e in enumerate(self.edges):
            self.index2edges[e[0]][e[1]] = round(self.edges_weights[i], 2)

        return coords

    def _mst(self, data, **kwargs):
        """Approximate minimum spanning tree built on an approximate k-NN graph.

        Instead of a full N x N distance matrix (O(N^2) memory), the
        neighbourhood graph is computed with NN-Descent (the same approximate
        nearest-neighbour search UMAP uses internally) on sparse fingerprints
        using the Jaccard (Tanimoto) metric - O(N*k) memory and roughly
        O(N^1.2) time, which makes the method applicable to large compound
        sets (~100k compounds).

        The spanning tree is computed on the k-NN graph and disconnected
        components are bridged by a second-level MST computed between
        component representatives (their highest-degree vertices, using
        exact pairwise Tanimoto similarities), so the result is always a
        single tree. The 2D layout of the tree is computed with Graphviz sfdp.

        Note: the k-NN graph does not necessarily contain all edges of the
        exact MST, hence the resulting tree is an *approximation* of the
        full-distance-matrix MST.
        """
        from scipy import sparse
        KNN = 25  # neighbours per compound in the approximate k-NN graph

        n = len(self.index_order)
        k = max(2, min(KNN, n))

        # by="fps": Tanimoto on the sparse fingerprints; any other source
        # (uploaded data, hybrid descriptors) uses the dense matrix passed in
        # as `data` with a real-valued metric
        use_fps = kwargs.get("by", "fps") == "fps"

        if use_fps:
            metric = "jaccard"

            if self.metric.lower() not in ["jaccard", "tanimoto"]:
                print(
                    "WARNING: mst on fingerprints supports only the Tanimoto"
                    f" (Jaccard) metric, '{self.metric}' requested - using Jaccard."
                )
        else:
            metric = (
                self.metric.lower()
                if self.metric.lower() in DENSE_MST_METRICS
                else "euclidean"
            )

        def dist2sim(d):
            # Jaccard distance -> Tanimoto similarity; other metrics -> 1/(1+d)
            return 1.0 - d if use_fps else 1.0 / (1.0 + d)

        if not use_fps:
            fps_sparse = None
            X = np.nan_to_num(np.asarray(data, dtype=np.float32))
        elif any(index not in self.index2fpobj for index in self.index_order):
            fps_sparse = sparse.csr_matrix(np.asarray(data, dtype=np.float32))
        else:
            # build a sparse binary fingerprint matrix directly from the bit
            # vectors (avoids materializing the dense N x n_bits matrix)
            indptr = [0]
            indices = []
            n_bits = 0

            for index in self.index_order:
                fp = self.index2fpobj[index]
                indices.extend(fp.GetOnBits())
                indptr.append(len(indices))
                n_bits = max(n_bits, fp.GetNumBits())

            fps_sparse = sparse.csr_matrix(
                (
                    np.ones(len(indices), dtype=np.float32),
                    np.asarray(indices, dtype=np.int32),
                    np.asarray(indptr, dtype=np.int64),
                ),
                shape=(n, n_bits),
            )

        print(
            f"\nCalculating approximate kNN graph [NN-Descent, metric={metric}, k={k}]: {n} compounds"
        )
        start = time.time()
        knn_indices, knn_dists, _knn_search_index = nearest_neighbors(
            fps_sparse if use_fps else X,
            k,
            metric,
            {},
            False,
            check_random_state(None),
            n_jobs=self.n_jobs,
        )
        print("kNN graph calculated:", round(time.time() - start, 2))

        # undirected union of the (directed) kNN edges, keeping the
        # smaller distance (higher similarity) per compound pair
        kn = knn_indices.shape[1]
        rows = np.repeat(np.arange(n), kn)
        cols = knn_indices.ravel()
        dists = knn_dists.ravel().astype(np.float64)

        valid = (rows != cols) & (cols >= 0) & np.isfinite(dists)
        if use_fps:
            valid &= dists < 1.0
        rows, cols, dists = rows[valid], cols[valid], dists[valid]

        edge_lo = np.minimum(rows, cols)
        edge_hi = np.maximum(rows, cols)
        key = edge_lo * n + edge_hi
        order = np.argsort(dists, kind="stable")
        unique_keys, first = np.unique(key[order], return_index=True)
        sel = order[first]
        edge_lo, edge_hi = edge_lo[sel], edge_hi[sel]
        edge_dists = dists[sel]
        edge_sims = dist2sim(edge_dists)

        print(f"kNN graph: {len(edge_sims)} unique edges")

        start = time.time()
        g = igraph.Graph(n)
        g.add_edges(np.column_stack([edge_lo, edge_hi]).tolist())
        g.es["weight"] = edge_dists.tolist()
        mst = g.spanning_tree(weights=g.es["weight"], return_tree=True)
        print("MST calculated:", round(time.time() - start, 2))

        membership = np.asarray(g.components().membership)
        n_components = int(membership.max()) + 1

        key2dist = dict(zip(unique_keys.tolist(), edge_dists.tolist()))
        tree_edges = [tuple(map(int, e)) for e in mst.get_edgelist()]
        tree_dists = [key2dist[min(u, v) * n + max(u, v)] for u, v in tree_edges]

        # bridge disconnected components by a second-level MST between
        # component representatives so that the result is a single tree
        if n_components > 1:
            print(f"Bridging {n_components} kNN graph components...")
            start = time.time()

            # representative of a component = its highest-degree compound
            by_degree = np.argsort(-np.asarray(g.degree()), kind="stable")
            reps = by_degree[np.unique(membership[by_degree], return_index=True)[1]]

            if use_fps:
                # exact pairwise Tanimoto distances between the representatives
                rep_fps = fps_sparse[reps].copy()
                rep_fps.data[:] = 1.0
                rep_sizes = np.asarray(rep_fps.sum(axis=1)).ravel()

                sim_blocks = []
                block = 2000

                for i0 in range(0, n_components, block):
                    inter = (rep_fps[i0 : i0 + block] @ rep_fps.T).toarray()
                    union = rep_sizes[i0 : i0 + block, None] + rep_sizes[None, :] - inter
                    sim_blocks.append(
                        np.divide(inter, union, out=np.zeros_like(inter), where=union > 0)
                    )

                rep_dist = 1.0 - np.vstack(sim_blocks)
            else:
                # exact pairwise distances between the representatives
                rep_dist = np.nan_to_num(
                    distance.cdist(X[reps], X[reps], metric=metric), nan=1e6
                )

            cu, cv = np.triu_indices(n_components, k=1)
            cg = igraph.Graph(n_components)
            cg.add_edges(np.column_stack([cu, cv]).tolist())
            cg.es["weight"] = rep_dist[cu, cv].tolist()
            cmst = cg.spanning_tree(weights=cg.es["weight"], return_tree=True)

            for u, v in cmst.get_edgelist():
                tree_edges.append((int(reps[u]), int(reps[v])))
                tree_dists.append(float(rep_dist[u, v]))

            print("Components bridged:", round(time.time() - start, 2))

        for (u, v), d in zip(tree_edges, tree_dists):
            self.index2edges[u][v] = round(float(dist2sim(d)), 3)

        self.link_params = {"metric": metric, "knn": k}

        # 2D layout: sfdp layout of the final (bridged) tree
        tree = igraph.Graph(n)
        tree.add_edges(tree_edges)
        tree.es["weight"] = [round(float(d), 5) for d in tree_dists]

        return sfdp_layout_mst(tree)

    def _mst_scaffolds(self, data, **kwargs):
        """Approximate minimum spanning tree over Murcko scaffolds, built on
        an approximate k-NN graph.

        The tree consists of a scaffold-scaffold backbone with compounds
        attached as leaves of their scaffold. Instead of a full S x S scaffold
        distance matrix, the neighbourhood graph between scaffolds is computed
        with NN-Descent (the same approximate nearest-neighbour search UMAP
        uses internally) on sparse scaffold fingerprints using the Jaccard
        (Tanimoto) metric - making the method applicable to large compound
        sets (~100k compounds).

        Disconnected components of the scaffold k-NN graph are bridged by a
        second-level MST computed between component representatives (their
        highest-degree scaffolds, using exact pairwise Tanimoto
        similarities), so the result is always a single tree. The 2D layout
        of the tree is computed with Graphviz sfdp.

        Note: the k-NN graph does not necessarily contain all edges of the
        exact scaffold MST, hence the resulting tree is an *approximation*.
        """
        from scipy import sparse

        KNN = 25  # neighbours per scaffold in the approximate k-NN graph

        scaffold_order = list(self.scaffold_index_order)
        n_scaffolds = len(scaffold_order)
        n_all = len(self.index_order)  # compounds + scaffold pseudo-nodes
        identity2value = {0: 0.01}  # non-zero weight for identical scaffolds

        # graph vertices = positions in the extended index_order
        pos_of_row = np.asarray(
            [self.scaffold_index2order[si] for si in scaffold_order]
        )
        scaffold_vertices = {int(v) for v in pos_of_row}
        row_of_pos = {int(pos_of_row[j]): j for j in range(n_scaffolds)}

        # sparse binary fingerprint matrix of the scaffolds
        indptr = [0]
        indices = []
        n_bits = 0

        for si in scaffold_order:
            fp = self.index2fpobj[si]
            indices.extend(fp.GetOnBits())
            indptr.append(len(indices))
            n_bits = max(n_bits, fp.GetNumBits())

        fps_sparse = sparse.csr_matrix(
            (
                np.ones(len(indices), dtype=np.float32),
                np.asarray(indices, dtype=np.int32),
                np.asarray(indptr, dtype=np.int64),
            ),
            shape=(n_scaffolds, n_bits),
        )

        edge_lo, edge_hi, edge_sims = [], [], []

        if n_scaffolds >= 3:
            k = max(2, min(KNN, n_scaffolds))
            print(
                f"\nCalculating approximate scaffold kNN graph [NN-Descent, metric=jaccard, k={k}]: {n_scaffolds} scaffolds"
            )
            start = time.time()
            knn_indices, knn_dists, _knn_search_index = nearest_neighbors(
                fps_sparse,
                k,
                "jaccard",
                {},
                False,
                check_random_state(None),
                n_jobs=self.n_jobs,
            )
            print("scaffold kNN graph calculated:", round(time.time() - start, 2))

            # undirected union of the (directed) kNN edges, keeping the
            # smaller distance (higher similarity) per scaffold pair
            kn = knn_indices.shape[1]
            rows = np.repeat(np.arange(n_scaffolds), kn)
            cols = knn_indices.ravel()
            dists = knn_dists.ravel().astype(np.float64)

            valid = (rows != cols) & (cols >= 0) & ~np.isnan(dists) & (dists < 1.0)
            rows, cols, dists = rows[valid], cols[valid], dists[valid]

            lo = np.minimum(rows, cols)
            hi = np.maximum(rows, cols)
            key = lo * n_scaffolds + hi
            order = np.argsort(dists, kind="stable")
            unique_keys, first = np.unique(key[order], return_index=True)
            sel = order[first]

            # map scaffold rows to graph vertex ids
            edge_lo = [int(v) for v in pos_of_row[lo[sel]]]
            edge_hi = [int(v) for v in pos_of_row[hi[sel]]]
            edge_sims = [float(s) for s in 1.0 - dists[sel]]

        elif n_scaffolds == 2:
            inter = (fps_sparse[0] @ fps_sparse[1].T).sum()
            union = fps_sparse[0].sum() + fps_sparse[1].sum() - inter
            sim = float(inter / union) if union > 0 else 0.0

            if sim > 0:
                edge_lo = [int(pos_of_row[0])]
                edge_hi = [int(pos_of_row[1])]
                edge_sims = [sim]

        print(f"scaffold kNN graph: {len(edge_sims)} unique edges")

        key2sim = {
            min(u, v) * n_all + max(u, v): s
            for u, v, s in zip(edge_lo, edge_hi, edge_sims)
        }

        # MST graph: scaffold-scaffold kNN edges (weight 1 - sim, identical
        # scaffolds remapped to 0.01) + compound attachment edges (weight 1)
        only_edges = list(zip(edge_lo, edge_hi))
        weights = [identity2value.get(1.0 - s, 1.0 - s) for s in edge_sims]

        if not self.only_scaffolds:
            print("Adding scaffold compound edges...")
            for u, v in self.scaffold_edges:
                only_edges.append((int(u), int(v)))
                weights.append(1)

        start = time.time()
        g = igraph.Graph(n_all)
        if only_edges:
            g.add_edges(only_edges)
            g.es["weight"] = weights
        mst = g.spanning_tree(weights=g.es["weight"], return_tree=True)
        print("MST calculated:", round(time.time() - start, 2))

        membership = np.asarray(g.components().membership)
        n_components = int(membership.max()) + 1

        tree_edges = [tuple(map(int, e)) for e in mst.get_edgelist()]
        tree_sims = [
            key2sim[min(u, v) * n_all + max(u, v)]
            if (u in scaffold_vertices and v in scaffold_vertices)
            else None
            for u, v in tree_edges
        ]

        # bridge disconnected scaffold components by a second-level MST
        # between component representatives so that the result is a single
        # tree (compound-only components occur only with only_scaffolds=True
        # and do not need bridging)
        if n_components > 1:
            print(f"Bridging scaffold kNN graph components...")
            start = time.time()

            degrees = np.asarray(g.degree())
            by_degree = np.argsort(-degrees, kind="stable")

            comp2rep = {}
            for v in by_degree:
                v = int(v)
                c = membership[v]
                if c not in comp2rep and v in scaffold_vertices:
                    comp2rep[c] = v

            rep_vertices = list(comp2rep.values())

            if len(rep_vertices) > 1:
                # exact pairwise Tanimoto similarities between representatives
                rep_rows = [row_of_pos[v] for v in rep_vertices]
                rep_fps = fps_sparse[rep_rows].copy()
                rep_fps.data[:] = 1.0
                rep_sizes = np.asarray(rep_fps.sum(axis=1)).ravel()

                sim_blocks = []
                block = 2000

                for i0 in range(0, len(rep_vertices), block):
                    inter = (rep_fps[i0 : i0 + block] @ rep_fps.T).toarray()
                    union = rep_sizes[i0 : i0 + block, None] + rep_sizes[None, :] - inter
                    sim_blocks.append(
                        np.divide(
                            inter, union, out=np.zeros_like(inter), where=union > 0
                        )
                    )

                rep_sim = np.vstack(sim_blocks)

                cu, cv = np.triu_indices(len(rep_vertices), k=1)
                cg = igraph.Graph(len(rep_vertices))
                cg.add_edges(np.column_stack([cu, cv]).tolist())
                cg.es["weight"] = (1.0 - rep_sim[cu, cv]).tolist()
                cmst = cg.spanning_tree(weights=cg.es["weight"], return_tree=True)

                for u, v in cmst.get_edgelist():
                    tree_edges.append((rep_vertices[u], rep_vertices[v]))
                    tree_sims.append(float(rep_sim[u, v]))

                print("Components bridged:", round(time.time() - start, 2))

        # links: scaffold-scaffold tree edges carry the Tanimoto similarity,
        # while scaffold-compound attachment edges carry no similarity value
        print("Creating index2edges...")
        for (u, v), s in zip(tree_edges, tree_sims):
            self.index2edges[u][v] = round(float(s), 2) if s is not None else None

        self.link_params = {"metric": "jaccard", "knn": KNN}

        # 2D layout: sfdp on the final (bridged) tree
        tree = igraph.Graph(n_all)
        if tree_edges:
            tree.add_edges(tree_edges)
            tree.es["weight"] = [
                1 if s is None else identity2value.get(round(1.0 - s, 5), round(1.0 - s, 5))
                for s in tree_sims
            ]

        return sfdp_layout_mst(tree)

    def arrange(
        self,
        by="fps",
        fps=None,
        method="pca",
        similarity_threshold=0.7,
        add_edges=None,
        weights=False,
        knn=None,
        add_scaffolds_category=False,
        only_scaffolds=False,
    ):
        self.dist_matrix = False
        self.pca50 = None
        self.umap50 = None
        self.edges = []
        self.edges_weights = []
        self.index2edges = defaultdict(dict)
        self.add_scaffolds_category = add_scaffolds_category
        self.only_scaffolds = only_scaffolds

        if knn is not None:
            knn = int(knn)

        similarity_threshold = float(similarity_threshold)
        bitvects = False

        if type(method) is not list:
            methods = [method]
        else:
            methods = method

            if "," in methods[0]:
                methods = [x.strip() for x in methods[0].split(",")]

        self.add_edges = add_edges

        if add_edges in [None, False]:
            self.add_edges = any([METHODS[m].get("edges", False) for m in methods])

        for method in methods:
            # Scaffold methods lay out compounds + scaffold pseudo-points
            # (self.index_order is extended by _arrange_by_scaffolds). Every
            # other method works on the compound rows only - its input
            # (fingerprints, self.data, distance matrix) has one row per
            # compound - so it sees the compound order while it runs.
            full_index_order = self.index_order
            if (
                method not in SCAFFOLD_METHODS
                and getattr(self, "compound_index_order", None) is not None
            ):
                self.index_order = self.compound_index_order

            try:
                if method in SCAFFOLD_METHODS:
                    # scaffolds are added once per ChemSpace, even when several
                    # scaffold methods or arrange() calls use them
                    if not getattr(self, "index2scaffold", None):
                        self.scaffold_index_order, self.scaffold_index2order = (
                            self._arrange_by_scaffolds()
                        )

                    # mst_scaffolds builds its own approximate kNN graph on the
                    # scaffold fingerprints - no full scaffold distance matrix needed
                    if method != "mst_scaffolds":
                        try:
                            self._calculate_distance_matrix(
                                index_order=self.scaffold_index_order,
                                index2order=self.scaffold_index2order,
                                method=method,
                            )
                        except Exception as e:
                            print(e)

                        if self.add_edges:
                            self._get_edges(
                                similarity_threshold=similarity_threshold,
                                knn=knn,
                                index_order=self.scaffold_index_order,
                                index2order=self.scaffold_index2order,
                                method=method,
                            )

                    data = self.data

                elif (by == "dm" or METHODS[method]["dm"]) and self.dist_matrix is False:
                    if fps is None:
                        fps = []
                        for index in self.index_order:
                            fps.append(self.index2fpobj[index])

                        bitvects = True

                    elif type(fps[0][1]) in [str, int] and not bitvects:
                        self._convert_fps_to_bitvects(fps)
                        bitvects = True

                    self._calculate_distance_matrix()

                    if self.add_edges:
                        self._get_edges(
                            similarity_threshold=similarity_threshold,
                            knn=knn,
                            method=method,
                        )

                    # dist_matrix = np.array([np.array(self.dist_matrix[index]) for index in self.index_order])
                    data = self.dist_matrix
                    by = "dm"

                elif by in ["data", "fps"]:
                    if by == "fps":
                        if fps is None and len(self.index2fpobj):
                            fps = []

                            for index in self.index_order:
                                fps.append(self.index2fpobj[index])

                        data = np.array([np.array([int(b) for b in fp]) for fp in fps])
                    else:
                        data = np.array([np.array(row) for row in self.data])

                if method != "none":
                    print(f"Calculating {METHODS[method]['label']}...")
                    feature_names = [f"{METHODS[method]['dim_label']} [{by}] {i}" for i in [1, 2]]
                    # every method gets its own edges: anything left over from a
                    # previous method in this call must not leak into its link set
                    self.index2edges = defaultdict(dict)
                    self.link_params = {}
                    coords = getattr(self, f"_{method}")(data, weights=weights, by=by)

                    if METHODS[method].get("edges", False) and len(self.index2edges):
                        self._store_link_set(
                            method=method,
                            by=by,
                            dims=feature_names,
                            params=dict(
                                self.link_params,
                                similarity_threshold=similarity_threshold
                                if method in ["csn", "csn_scaffolds"]
                                else None,
                            ),
                        )

                    index2coords = {
                        index: coords[i] for i, index in enumerate(self.index_order)
                    }

                    for index, values in self.chemical_space["points"].items():
                        if index in index2coords:
                            point_features = self.chemical_space["points"][index][
                                self.KEYS.get("features", "features")
                            ]
                            features = [
                                round(index2coords[index][0], 5),
                                round(index2coords[index][1], 5),
                            ]
                            features.extend(point_features)
                            self.chemical_space["points"][index][
                                self.KEYS.get("features", "features")
                            ] = features
                        elif index in getattr(self, "index2scaffold", {}):
                            # scaffold point on a compound layout: the mean
                            # position of its compounds (as for the layouts
                            # computed before the scaffolds were added)
                            members = [
                                index2coords[i]
                                for i in self.scaffold2indexes[
                                    self.index2scaffold[index]
                                ]
                                if i in index2coords
                            ]
                            features = [
                                round(float(np.mean([c[0] for c in members])), 5)
                                if members
                                else None,
                                round(float(np.mean([c[1] for c in members])), 5)
                                if members
                                else None,
                            ]
                            features.extend(
                                self.chemical_space["points"][index][
                                    self.KEYS.get("features", "features")
                                ]
                            )
                            self.chemical_space["points"][index][
                                self.KEYS.get("features", "features")
                            ] = features
                        else:
                            self.chemical_space["points"].pop(index, None)

                    feature_names.extend(self.chemical_space.get("feature_names", []))
                    self.chemical_space["feature_names"] = feature_names
            finally:
                self.index_order = full_index_order

    def _store_link_set(self, method, by, dims, params=None, label=None, set_id=None):
        """Stores the current self.index2edges as a named link set.

        Link sets live in the top-level "link_sets" object of the chemical
        space, keyed by their id:

            {"label": "MST [fps]", "method": "mst", "by": "fps",
             "params": {...}, "dims": ["MST [fps] 1", "MST [fps] 2"],
             "weight_label": "Similarity", "weighted": true,
             "links": {"<point id>": [[<point id>, <weight>], ...]}}

        "dims" are the feature names of the layout the set belongs to; several
        sets may share the same dims. Every edge is stored once.

        The layout methods fill self.index2edges with graph vertex
        *positions* in self.index_order (the order the layout was computed
        on), not point ids. The two differ as soon as index_order has gaps,
        e.g. when a row with an empty structure is dropped, so positions are
        translated to point ids here.
        """
        dim_label = METHODS[method]["dim_label"]
        set_id = set_id or f"{method}|{by}"
        label = label or f"{dim_label} [{by}]"
        links = {}
        weighted = False
        pos2id = self.index_order

        for pos, es in self.index2edges.items():
            cid = pos2id[pos]
            if cid not in self.chemical_space["points"]:
                continue

            items = []
            for e_pos, weight in es.items():
                e = pos2id[e_pos]
                if e not in self.chemical_space["points"]:
                    continue
                if weight is not None:
                    weighted = True
                    weight = float(weight)
                items.append([int(e), weight])

            if items:
                links[str(cid)] = items

        link_sets = self.chemical_space.setdefault("link_sets", {})

        # never overwrite an existing set (e.g. the same method run again on
        # another data source or with other parameters)
        base_id, suffix = set_id, 2
        while set_id in link_sets:
            set_id = f"{base_id}|{suffix}"
            suffix += 1

        link_sets[set_id] = {
            "label": label,
            "method": method,
            "by": by,
            "params": {k: v for k, v in (params or {}).items() if v is not None},
            "dims": list(dims),
            "weight_label": "Similarity",
            "weighted": weighted,
            "links": links,
        }

        return set_id

    def _arrange_by_scaffolds(self, align_by_scaffold=True):
        self.scaffold2indexes = {}
        self.scaffold2index_orders = {}
        self.scaffold2rdmol = {}
        self.index2scaffold = {}

        count = len(self.index_order)
        print(f"Extracting Murcko scaffolds: {count} compounds")
        start = time.time()

        items = [(index, self.index2rdmol[index]) for index in self.index_order]

        # parallel scaffold extraction; executor.map preserves the input
        # order, so the scaffold numbering/grouping below is identical to
        # the sequential computation
        if self.n_jobs and self.n_jobs > 1 and count > 1000:
            results = []

            with ProcessPoolExecutor(max_workers=self.n_jobs) as executor:
                for i, r in enumerate(
                    executor.map(_scaffold_worker, items, chunksize=256)
                ):
                    results.append(r)

                    if i % 10000 == 0:
                        print(f"{i}/{count}")
        else:
            results = [_scaffold_worker(item) for item in items]

        print("Scaffolds extracted:", round(time.time() - start, 2))

        for i, (index, scaffold_smiles) in enumerate(results):
            if scaffold_smiles not in self.scaffold2rdmol:
                rdmol = Chem.MolFromSmiles(scaffold_smiles)
                self.scaffold2rdmol[scaffold_smiles] = (
                    rdmol if rdmol is not None else Chem.MolFromSmiles("")
                )

            if scaffold_smiles in self.scaffold2indexes:
                self.scaffold2indexes[scaffold_smiles].append(index)
                self.scaffold2index_orders[scaffold_smiles].append(i)
            else:
                self.scaffold2indexes[scaffold_smiles] = [index]
                self.scaffold2index_orders[scaffold_smiles] = [i]

        self.compound_index_order = list(self.index_order)
        index2order = {}
        index_order = []
        order = len(self.index_order)

        for index, scaffold in enumerate(
            self.scaffold2indexes.keys(), self.index_order[-1] + 1
        ):
            self.index2fpobj[index] = FP2FNC[self.fp].GetFingerprint(
                self.scaffold2rdmol[scaffold]
            )
            self.index2scaffold[index] = scaffold
            self.index2rdmol[index] = self.scaffold2rdmol[scaffold]
            self.index_order.append(index)
            index_order.append(index)
            index2order[index] = order
            order += 1

        self.scaffold_edges = []
        self.scaffold_edges_weights = []

        for index_1, scaffold in self.index2scaffold.items():
            for index_2 in self.scaffold2index_orders[scaffold]:
                self.scaffold_edges.append((index2order[index_1], index_2))
                self.scaffold_edges_weights.append(1)

        self._add_scaffolds_to_chemical_space()

        return index_order, index2order

    def _add_scaffolds_to_chemical_space(self):
        for index, scaffold in self.index2scaffold.items():
            label = f"Scaffold {index - len(self.data) + 1}"

            self.chemical_space["points"][index] = {
                self.KEYS.get("object_ids", "object_ids"): [label],
                self.KEYS.get("label", "label"): label,
                self.KEYS.get("features", "features"): [],
            }

            if not self.only_scaffolds:
                self.chemical_space["points"][index]["links"] = [
                    [x] for x in self.scaffold2indexes[scaffold]
                ]
            else:
                self.chemical_space["points"][index][
                    self.KEYS.get("object_ids", "object_ids")
                ].extend(
                    [
                        str(self.index2id[i])
                        for i in self.scaffold2index_orders[scaffold]
                    ]
                )

            for i, f in enumerate(self.chemical_space.get("feature_names", [])):
                values = [
                    self.chemical_space["points"][x][
                        self.KEYS.get("features", "features")
                    ][i]
                    for x in self.scaffold2indexes[scaffold]
                ]
                values = [v for v in values if v is not None]
                value = round(np.mean(values), 2) if len(values) else None
                self.chemical_space["points"][index][
                    self.KEYS.get("features", "features")
                ].append(value)

            self.chemical_space["compounds"][label] = {
                self.KEYS.get("smiles", "smiles"): scaffold,
                # "color": "red"
            }

            if self.only_scaffolds:
                for i in self.scaffold2index_orders[scaffold]:
                    self.chemical_space["points"].pop(i, None)

        if self.only_scaffolds and self.category_field:
            pass

        elif self.add_scaffolds_category:
            if not self.chemical_space.get("categories", False):
                self.chemical_space["categories"] = []

            self.chemical_space["categories"].append(
                {
                    self.KEYS.get("label", "label"): "scaffolds",
                    "color": "gray",
                    "points": list(self.index2scaffold.keys()),
                    "shape": "circle",
                }
            )

    def export_chemical_space_as_html(
        self,
        htmldir=".",
    ):
        """Export a simple HTML page with embedded chemical space and dependencies into a given directory."""
        if not os.path.exists(htmldir):
            os.makedirs(htmldir)

        chemspace_json = self.export_chemical_space_as_json(minify=True, dump=True)

        libs = [
            (
                "chemspace-0.2.0.min.js",
                "https://openscreen.cz/software/chemspace/static/js/chemspace-0.2.0.min.js",
            ),
            ("jquery-3.3.1.min.js", "https://code.jquery.com/jquery-3.3.1.min.js"),
            ("konva.min.js", "https://cdn.rawgit.com/konvajs/konva/1.7.6/konva.min.js"),
        ]

        js_html = []
        for l in libs:
            js_html.append("<script src='{}'></script>".format(l[0]))

        settings = {"target": "chemspace"}

        template = """<html>
        <head>
            {}
            <script>
                $(document).ready(function() {{
                    var data = {};
                    var chemspace = new ChemSpace({});
                    chemspace.read_data(data);
                    chemspace.draw();
                }});
            </script>
        </head>

        <body>
            <div id="chemspace"></div>
        </body>
        </html>""".format("\n".join(js_html), chemspace_json, json.dumps(settings))

        for l in libs:
            lib, url = l
            try:
                source = requests.get(url)
                source_html = source.read()

                with open(os.path.join(htmldir, lib), "w") as output:
                    output.write(source_html)
            except requests.exceptions.RequestException as e:
                raise Exception(
                    """
                        \nCan't download file {}.\nPlease check your internet connection and try again.\nIf the error persists there can be something wrong with the InCHlib server.\n""".format(
                        url
                    )
                )

        with open(os.path.join(htmldir, "chemspace.html"), "w") as output:
            output.write(template)

    def export_chemical_space_as_json(self, filename=None, minify=False, dump=True):
        """Returns space in a JSON format or exports it to the file specified by the filename parameter."""
        space_json = self.chemical_space

        if minify:
            space_json = json.dumps(space_json, ignore_nan=True)
            space_json = self._minify_data(space_json)
        elif dump:
            space_json = json.dumps(space_json, indent=4, ignore_nan=True)

        if filename:
            output = open(filename, "w")
            output.write(space_json)

        return space_json

    def _minify_data(self, data):
        return jsmin.jsmin(data)


def _process_(arguments):
    s = ChemSpace(
        write_structures=False if arguments.dont_write_structures else True,
        fp=arguments.fingerprint,
        category_field=arguments.category_field,
        category_field_delimiter=arguments.category_field_delimiter,
        label_field=arguments.label_field,
        compound_structure_field=arguments.compound_structure_field,
        keep_unparsable_structures=arguments.keep_unparsable_structures,
        fingerprint_field=arguments.fingerprint_field,
        metric=arguments.similarity_metric,
        compressed_data_format=arguments.compressed_data_format,
        round_values=arguments.round_values,
        n_jobs=arguments.n_jobs,
    )

    if arguments.data_file.split(".")[-1].lower() == "sdf":
        s.read_sdf(arguments.data_file)
    else:
        s.read_csv(
            arguments.data_file,
            arguments.data_delimiter,
            arguments.data_header,
            arguments.missing_values,
            arguments.remove_columns,
        )

    if s.compound_structure_field is not False or s.sdf == True:
        if arguments.physico_chemical_properties:
            s.add_physico_chemical_properties()

    if arguments.normalize:
        s.normalize_data()

    if arguments.arrange_by:
        s.arrange(
            method=arguments.dimensional_reduction_method,
            similarity_threshold=float(arguments.compound_similarity_threshold),
            add_edges=arguments.add_edges,
            by=arguments.arrange_by,
            knn=arguments.knn,
            add_scaffolds_category=arguments.add_scaffolds_category,
            only_scaffolds=arguments.only_scaffolds,
        )

    if arguments.html_dir:
        s.export_chemical_space_as_html(arguments.html_dir)
    elif arguments.output_file:
        s.export_chemical_space_as_json(
            arguments.output_file, minify=arguments.minify_output
        )
    else:
        print(s.export_chemical_space_as_json(minify=arguments.minify_output))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )

    parser.add_argument(
        "data_file",
        type=str,
        help="csv(text) data file with delimited values or a sdf file",
    )
    parser.add_argument(
        "-dh",
        "--data_header",
        default=False,
        help="whether the first row of data file is a header",
        action="store_true",
    )
    parser.add_argument(
        "-dd",
        "--data_delimiter",
        type=str,
        default=",",
        help="delimiter of values in data file",
    )
    parser.add_argument("-o", "--output_file", type=str, help="the name of output file")
    parser.add_argument(
        "-fpf",
        "--fingerprint_field",
        type=str,
        default=False,
        help="set a fingerprint field name in case it is in the data file",
    )
    parser.add_argument(
        "-cf",
        "--category_field",
        type=str,
        default=False,
        help="set a category field name in case it is in the data file",
    )
    parser.add_argument(
        "-cfd",
        "--category_field_delimiter",
        type=str,
        default=False,
        help="a category field delimiter",
    )
    parser.add_argument(
        "-lf",
        "--label_field",
        type=str,
        default=False,
        help="set a label field name in case it is in the data file",
    )
    parser.add_argument(
        "-af",
        "--activity_field",
        type=str,
        default=False,
        help="set an activity field name in case it is in the data file",
    )
    parser.add_argument(
        "-csf",
        "--compound_structure_field",
        type=str,
        default=False,
        help="the name of a column with a compound structure",
    )
    parser.add_argument(
        "-kus",
        "--keep_unparsable_structures",
        default=False,
        help="keep data even if the compound structure is not parsed",
        action="store_true",
    )
    parser.add_argument(
        "-fp",
        "--fingerprint",
        type=str,
        default="ecfp4",
        help="fingerprint used for a compound representation (ecfp4, ecfp6, maccs, topological, atom_pairs)",
    )
    # parser.add_argument("-c", "--compounds", type=str, default=None, help="csv(text) compound file with delimited values in a form: id,smiles")
    # parser.add_argument("-cd", "--compounds_delimiter", type=str, default=",", help="delimiter of values in compound file")
    parser.add_argument(
        "-arr",
        "--arrange_by",
        default="data",
        help="arrange data by compound structures (distance matrix) or by input data (data/fps)",
        type=str,
    )
    parser.add_argument(
        "-asc",
        "--add_scaffolds_category",
        default=False,
        help="add scaffolds as a category (only for arrange by csn_scaffolds)",
        type=str,
    )
    parser.add_argument(
        "-osc",
        "--only_scaffolds",
        default=False,
        help="add only scaffolds to chemical space, point IDs added as object IDs",
        action="store_true",
    )
    parser.add_argument(
        "-cst",
        "--compound_similarity_threshold",
        default=0.7,
        help="compound similarity threshold",
    )
    parser.add_argument(
        "-drm",
        "--dimensional_reduction_method",
        nargs="+",
        type=str,
        default="pca",
        help="which method use for dimensional reduction (pca/mds/umap/flodr/tsne/csn/csn_scaffolds/nn/mst/mst_scaffolds)",
    )
    parser.add_argument(
        "-dws",
        "--dont_write_structures",
        default=False,
        help="dont write structures to output file",
        action="store_true",
    )
    parser.add_argument(
        "-min",
        "--minify_output",
        default=False,
        help="minify the JSON output format",
        action="store_true",
    )
    parser.add_argument(
        "-html",
        "--html_dir",
        type=str,
        default=False,
        help="the directory to store HTML page with dependencies",
    )
    parser.add_argument(
        "-pcp",
        "--physico_chemical_properties",
        default=False,
        help="calculate basic phyisico-chemical properties and add them ass features",
        action="store_true",
    )
    parser.add_argument(
        "-edges",
        "--add_edges",
        default=False,
        help="add edges based on compound similarity to the graph",
        action="store_true",
    )
    parser.add_argument(
        "-n",
        "--normalize",
        default=False,
        help="normalize data to [0, 1] range",
        action="store_true",
    )
    parser.add_argument(
        "-mv",
        "--missing_values",
        type=str,
        default=False,
        help="define the string representating missing values in the data",
    )
    parser.add_argument(
        "-knn",
        "--knn",
        type=int,
        default=None,
        help="the number of neighbours (k) used for the construction of csn using the nn method",
    )
    parser.add_argument(
        "-sm",
        "--similarity_metric",
        type=str,
        default="jaccard",
        help="similarity metric",
    )
    parser.add_argument(
        "-rmc",
        "--remove_columns",
        nargs="+",
        default=False,
        help="columns in data that should not be used",
    )
    parser.add_argument(
        "-cdf",
        "--compressed_data_format",
        default=False,
        help="use shorter data keys",
        action="store_true",
    )
    parser.add_argument(
        "-rv",
        "--round_values",
        type=int,
        default=False,
        help="the number of decimal places used for rounding",
    )
    parser.add_argument(
        "-njobs",
        "--n_jobs",
        type=int,
        default=1,
        help="the number of CPUs/threads to use for distance matrix calculation",
    )

    args = parser.parse_args()
    _process_(args)
