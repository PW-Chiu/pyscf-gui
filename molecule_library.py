##########
# 從元素找分子 (週期表選分子用)
#
#   ELEMENTS                      週期表的元素 (原子序 1-86) 和在表上的位置
#   formula(counts)               {"H": 2, "O": 1} -> "H2O" (Hill 順序: C, H, 其他照字母)
#   candidates(counts)            內建分子庫裡, 元素種類一樣的分子 (原子數也一樣的排前面)
#   default_spin(atoms, charge)   依電子數決定 spin (偶數 -> 0, 奇數 -> 1)
#   pubchem_search(counts)        用化學式到 PubChem 查 (要網路)
#   pubchem_atoms(cid)            從 PubChem 下載 3D 座標
#   bonds(atoms), angles(atoms)   掃描可以用的鍵長、鍵角
#   moving_atoms(...)             改變鍵長 / 鍵角時要跟著動的原子
#
# 分子的格式 (dict):
#   name     名稱             atoms    [[元素, x, y, z], ...]  (Å)
#   charge   總電荷           spin     未成對電子數 = 2S
#   source   座標的來源 (畫面上顯示)
#
# 程式分成六段:
#   第一段  元素
#   第二段  座標工具 (內部座標 -> 直角座標)
#   第三段  內建分子庫
#   第四段  化學式、電子數、找候選分子
#   第五段  PubChem
#   第六段  掃描用: 鍵長、鍵角、會跟著動的原子
##########
import json
import re
import urllib.request
import urllib.error

import numpy as np

from molecule_view import find_bonds
from i18n import tr


##############################################################################
# 第一段  元素
##############################################################################

SYMBOLS = ("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn "
           "Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba "
           "La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg "
           "Tl Pb Bi Po At Rn").split()

NAMES = ("Hydrogen Helium Lithium Beryllium Boron Carbon Nitrogen Oxygen Fluorine Neon "
         "Sodium Magnesium Aluminium Silicon Phosphorus Sulfur Chlorine Argon Potassium Calcium "
         "Scandium Titanium Vanadium Chromium Manganese Iron Cobalt Nickel Copper Zinc "
         "Gallium Germanium Arsenic Selenium Bromine Krypton Rubidium Strontium Yttrium Zirconium "
         "Niobium Molybdenum Technetium Ruthenium Rhodium Palladium Silver Cadmium Indium Tin "
         "Antimony Tellurium Iodine Xenon Caesium Barium Lanthanum Cerium Praseodymium Neodymium "
         "Promethium Samarium Europium Gadolinium Terbium Dysprosium Holmium Erbium Thulium Ytterbium "
         "Lutetium Hafnium Tantalum Tungsten Rhenium Osmium Iridium Platinum Gold Mercury "
         "Thallium Lead Bismuth Polonium Astatine Radon").split()

Z = {s: i for i, s in enumerate(SYMBOLS, start=1)}           # 原子序

#單一原子基態的未成對電子數 (Hund 規則); 沒列出的用電子數奇偶
ATOM_SPIN = dict(zip(SYMBOLS[:54], [
    1, 0, 1, 0, 1, 2, 3, 2, 1, 0, 1, 0, 1, 2, 3, 2, 1, 0,
    1, 0, 1, 2, 3, 6, 5, 4, 3, 2, 1, 0, 1, 2, 3, 2, 1, 0,
    1, 0, 1, 2, 5, 6, 5, 4, 3, 0, 1, 0, 1, 2, 3, 2, 1, 0]))


#元素在週期表上的位置 (列, 行), 列 0-5 = 第 1-6 週期, 列 7 = 鑭系 (表下面另外一列)
def table_position(z):
    if z <= 2:
        return 0, (0 if z == 1 else 17)
    for period, (first, last) in enumerate([(3, 10), (11, 18)], start=1):
        if first <= z <= last:
            k = z - first
            return period, (k if k < 2 else k + 10)
    for period, first in [(3, 19), (4, 37)]:
        if first <= z < first + 18:
            return period, z - first
    if z in (55, 56):
        return 5, z - 55
    if 57 <= z <= 71:
        return 7, z - 57 + 2
    return 5, z - 72 + 3


#元素的種類 (週期表上的顏色用)
def category(z):
    s = SYMBOLS[z - 1]
    if s in ("He", "Ne", "Ar", "Kr", "Xe", "Rn"):
        return "noble"
    if s in ("H", "C", "N", "O", "P", "S", "Se"):
        return "nonmetal"
    if s in ("F", "Cl", "Br", "I", "At"):
        return "halogen"
    if s in ("Li", "Na", "K", "Rb", "Cs"):
        return "alkali"
    if s in ("Be", "Mg", "Ca", "Sr", "Ba"):
        return "alkaline"
    if s in ("B", "Si", "Ge", "As", "Sb", "Te", "Po"):
        return "metalloid"
    if 57 <= z <= 71:
        return "lanthanide"
    if 21 <= z <= 30 or 39 <= z <= 48 or 72 <= z <= 80:
        return "transition"
    return "metal"


ELEMENTS = [{"z": z, "symbol": s, "name": n, "position": table_position(z), "category": category(z)}
            for z, (s, n) in enumerate(zip(SYMBOLS, NAMES), start=1)]


##############################################################################
# 第二段  座標工具
##############################################################################

#內部座標 (Z-matrix) -> 直角座標 (Å)
#每一行: (元素,) 或 (元素, a, 鍵長) 或 (元素, a, 鍵長, b, 鍵角) 或 (元素, a, 鍵長, b, 鍵角, c, 二面角)
#a, b, c 是前面原子的編號 (從 1 開始); 角度單位: 度
def zmatrix(rows):
    xyz = []
    for row in rows:
        if len(row) == 1:
            p = np.zeros(3)
        elif len(row) == 3:
            p = xyz[row[1] - 1] + np.array([0.0, 0.0, row[2]])
        else:
            a = xyz[row[1] - 1]
            b = xyz[row[3] - 1]
            if len(row) == 5:                                 # 沒有二面角: 放在 xz 平面
                c = b + np.array([1.0, 0.0, 0.0]) if np.linalg.norm(np.cross(b - a, [1.0, 0, 0])) > 1e-6 \
                    else b + np.array([0.0, 1.0, 0.0])
                dihedral = 0.0
            else:
                c = xyz[row[5] - 1]
                dihedral = row[6]
            p = place(a, b, c, row[2], row[4], dihedral)
        xyz.append(p)
    return center([[row[0], *p] for row, p in zip(rows, xyz)])


#新原子: 和 a 的距離 = r, 和 a-b 的夾角 = angle, 二面角 (新原子-a-b-c) = dihedral
def place(a, b, c, r, angle, dihedral):
    angle, dihedral = np.radians(angle), np.radians(dihedral)
    bc = (b - c) / np.linalg.norm(b - c)
    ab = (a - b) / np.linalg.norm(a - b)
    n = np.cross(bc, ab)
    if np.linalg.norm(n) < 1e-8:                              # b, c, a 在一直線上: 隨便找一個垂直的方向
        n = np.cross(ab, [1.0, 0, 0]) if abs(ab[0]) < 0.9 else np.cross(ab, [0, 1.0, 0])
    n /= np.linalg.norm(n)
    m = np.cross(n, ab)
    d = np.array([-r * np.cos(angle),
                  r * np.sin(angle) * np.cos(dihedral),
                  r * np.sin(angle) * np.sin(dihedral)])
    return a + d[0] * ab + d[1] * m + d[2] * n


#中心原子 + 幾個一樣的原子圍成金字塔 (例如 NH3, CH4 少一個 H); 任兩個配位原子和中心的夾角 = angle
def pyramid(center_atom, ligand, r, angle, count=3):
    #配位原子和 -z 軸的夾角 theta: cos(angle) = cos²θ + sin²θ cos(360/count)
    c = np.cos(2 * np.pi / count)
    cos_t = np.sqrt((np.cos(np.radians(angle)) - c) / (1 - c))
    sin_t = np.sqrt(1 - cos_t ** 2)
    atoms = [[center_atom, 0.0, 0.0, 0.0]]
    for k in range(count):
        phi = 2 * np.pi * k / count
        atoms.append([ligand, r * sin_t * np.cos(phi), r * sin_t * np.sin(phi), -r * cos_t])
    return atoms


#四面體 (例如 CH4): 金字塔再加一個往 +z 的原子
def tetrahedron(center_atom, ligand, r):
    atoms = pyramid(center_atom, ligand, r, 109.4712206)
    return center(atoms + [[ligand, 0.0, 0.0, r]])


#平面三角形 (例如 BF3)
def trigonal(center_atom, ligand, r):
    return [[center_atom, 0.0, 0.0, 0.0]] + [
        [ligand, r * np.cos(2 * np.pi * k / 3), r * np.sin(2 * np.pi * k / 3), 0.0] for k in range(3)]


#座標移到原子的幾何中心, 四捨五入到 6 位
def center(atoms):
    xyz = np.array([a[1:] for a in atoms], dtype=float)
    xyz -= xyz.mean(axis=0)
    return [[a[0], *[round(float(v), 6) + 0.0 for v in p]] for a, p in zip(atoms, xyz)]


##############################################################################
# 第三段  內建分子庫
##############################################################################

EXP = "Built-in: experimental geometry"
TYP = "Built-in: typical bond lengths (optimize first)"


#(名稱, 原子, 電荷, spin, 來源)
def _library():
    m = []

    def add(name, atoms, charge=0, spin=0, source=EXP):
        m.append({"name": name, "atoms": center(atoms), "charge": charge, "spin": spin, "source": source})

    #雙原子分子 (鍵長 Å)
    for name, a, b, r, spin in [
            ("Hydrogen", "H", "H", 0.7414, 0), ("Lithium hydride", "Li", "H", 1.5949, 0),
            ("Nitrogen", "N", "N", 1.0977, 0), ("Oxygen (triplet)", "O", "O", 1.2075, 2),
            ("Fluorine", "F", "F", 1.4119, 0), ("Chlorine", "Cl", "Cl", 1.9879, 0),
            ("Hydrogen fluoride", "H", "F", 0.9168, 0), ("Hydrogen chloride", "H", "Cl", 1.2746, 0),
            ("Hydrogen bromide", "H", "Br", 1.4145, 0), ("Carbon monoxide", "C", "O", 1.1283, 0),
            ("Nitric oxide (radical)", "N", "O", 1.1508, 1), ("Hydroxyl radical", "O", "H", 0.9697, 1),
            ("Lithium fluoride", "Li", "F", 1.5639, 0), ("Sodium chloride", "Na", "Cl", 2.3609, 0)]:
        add(name, [[a, 0, 0, 0], [b, 0, 0, r]], spin=spin)
    add("Hydrogen molecular ion", [["H", 0, 0, 0], ["H", 0, 0, 1.0570]], charge=1, spin=1)
    add("Hydroxide ion", [["O", 0, 0, 0], ["H", 0, 0, 0.9640]], charge=-1)

    #三原子分子
    add("Water", zmatrix([("O",), ("H", 1, 0.9572), ("H", 1, 0.9572, 2, 104.52)]))
    add("Hydrogen sulfide", zmatrix([("S",), ("H", 1, 1.3356), ("H", 1, 1.3356, 2, 92.11)]))
    add("Carbon dioxide", zmatrix([("C",), ("O", 1, 1.1600), ("O", 1, 1.1600, 2, 180.0)]))
    add("Hydrogen cyanide", zmatrix([("C",), ("N", 1, 1.1532), ("H", 1, 1.0655, 2, 180.0)]))
    add("Nitrous oxide", zmatrix([("N",), ("N", 1, 1.1273), ("O", 2, 1.1851, 1, 180.0)]))
    add("Ozone", zmatrix([("O",), ("O", 1, 1.2716), ("O", 1, 1.2716, 2, 116.78)]))
    add("Sulfur dioxide", zmatrix([("S",), ("O", 1, 1.4308), ("O", 1, 1.4308, 2, 119.33)]))
    add("Nitrogen dioxide (radical)", zmatrix([("N",), ("O", 1, 1.1934), ("O", 1, 1.1934, 2, 134.1)]), spin=1)
    add("Hypochlorous acid", zmatrix([("O",), ("H", 1, 0.9643), ("Cl", 1, 1.6891, 2, 102.96)]))

    #四原子以上
    add("Ammonia", pyramid("N", "H", 1.0124, 106.67))
    add("Phosphine", pyramid("P", "H", 1.4200, 93.345))
    add("Hydronium ion", pyramid("O", "H", 0.9760, 111.3), charge=1, source=TYP)
    add("Boron trifluoride", trigonal("B", "F", 1.3070))
    add("Methane", tetrahedron("C", "H", 1.0870))
    add("Silane", tetrahedron("Si", "H", 1.4798))
    add("Ammonium ion", tetrahedron("N", "H", 1.0300), charge=1, source=TYP)
    add("Hydrogen peroxide", zmatrix([("O",), ("O", 1, 1.4556), ("H", 1, 0.9653, 2, 102.32),
                                      ("H", 2, 0.9653, 1, 102.32, 3, 113.70)]))
    add("Formaldehyde", zmatrix([("C",), ("O", 1, 1.2050), ("H", 1, 1.1110, 2, 121.935),
                                 ("H", 1, 1.1110, 2, 121.935, 3, 180.0)]))
    add("Acetylene", [["C", 0, 0, 0.6015], ["C", 0, 0, -0.6015],
                      ["H", 0, 0, 0.6015 + 1.0630], ["H", 0, 0, -0.6015 - 1.0630]])
    add("Ethylene", zmatrix([("C",), ("C", 1, 1.3305), ("H", 1, 1.0805, 2, 121.3),
                             ("H", 1, 1.0805, 2, 121.3, 3, 180.0), ("H", 2, 1.0805, 1, 121.3, 3, 0.0),
                             ("H", 2, 1.0805, 1, 121.3, 3, 180.0)]))
    add("Methyl chloride", zmatrix([("C",), ("Cl", 1, 1.7760), ("H", 1, 1.0854, 2, 108.6),
                                    ("H", 1, 1.0854, 2, 108.6, 3, 120.0), ("H", 1, 1.0854, 2, 108.6, 3, -120.0)]))
    add("Methanol", zmatrix([("C",), ("O", 1, 1.4246), ("H", 2, 0.9451, 1, 108.53),
                             ("H", 1, 1.0936, 2, 107.0, 3, 180.0), ("H", 1, 1.0936, 2, 112.0, 3, 61.0),
                             ("H", 1, 1.0936, 2, 112.0, 3, -61.0)]))
    add("Ethane", zmatrix([("C",), ("C", 1, 1.5351), ("H", 1, 1.0940, 2, 111.17),
                           ("H", 1, 1.0940, 2, 111.17, 3, 120.0), ("H", 1, 1.0940, 2, 111.17, 3, -120.0),
                           ("H", 2, 1.0940, 1, 111.17, 3, 180.0), ("H", 2, 1.0940, 1, 111.17, 3, 60.0),
                           ("H", 2, 1.0940, 1, 111.17, 3, -60.0)]))
    add("Ethanol", zmatrix([("C",), ("C", 1, 1.512), ("O", 2, 1.431, 1, 107.8),
                            ("H", 3, 0.960, 2, 108.5, 1, 180.0),
                            ("H", 2, 1.094, 1, 110.0, 3, 120.0), ("H", 2, 1.094, 1, 110.0, 3, -120.0),
                            ("H", 1, 1.094, 2, 110.5, 3, 180.0), ("H", 1, 1.094, 2, 110.5, 3, 60.0),
                            ("H", 1, 1.094, 2, 110.5, 3, -60.0)]), source=TYP)
    add("Dimethyl ether", zmatrix([("O",), ("C", 1, 1.410), ("C", 1, 1.410, 2, 111.7),
                                   ("H", 2, 1.094, 1, 107.2, 3, 180.0), ("H", 2, 1.094, 1, 110.8, 3, 60.0),
                                   ("H", 2, 1.094, 1, 110.8, 3, -60.0),
                                   ("H", 3, 1.094, 1, 107.2, 2, 180.0), ("H", 3, 1.094, 1, 110.8, 2, 60.0),
                                   ("H", 3, 1.094, 1, 110.8, 2, -60.0)]), source=TYP)
    ring = []
    for k in range(6):
        phi = np.pi / 3 * k
        ring.append(["C", 1.397 * np.cos(phi), 1.397 * np.sin(phi), 0.0])
    for k in range(6):
        phi = np.pi / 3 * k
        ring.append(["H", 2.481 * np.cos(phi), 2.481 * np.sin(phi), 0.0])
    add("Benzene", ring)
    return m


LIBRARY = _library()


##############################################################################
# 第四段  化學式、電子數、找候選分子
##############################################################################

#原子列表 -> {"H": 2, "O": 1}
def composition(atoms):
    counts = {}
    for a in atoms:
        counts[a[0]] = counts.get(a[0], 0) + 1
    return counts


#化學式 (Hill 順序): 有 C 時 C, H 先, 其他照字母; 沒有 C 時全部照字母
def formula(counts):
    counts = {s: n for s, n in counts.items() if n > 0}
    if "C" in counts:
        order = ["C"] + (["H"] if "H" in counts else []) + sorted(s for s in counts if s not in ("C", "H"))
    else:
        order = sorted(counts)
    return "".join(s + (str(counts[s]) if counts[s] > 1 else "") for s in order)


def electrons(atoms, charge=0):
    return sum(Z[a[0]] for a in atoms) - charge


#預設的 spin: 電子數偶數 -> 0 (單重態), 奇數 -> 1 (雙重態); 單一原子照 Hund 規則
def default_spin(atoms, charge=0):
    if len(atoms) == 1 and charge == 0 and atoms[0][0] in ATOM_SPIN:
        return ATOM_SPIN[atoms[0][0]]
    return electrons(atoms, charge) % 2


#內建分子庫裡元素種類和 counts 一樣的分子; 原子數完全一樣的排前面
#counts 是空的 -> 整個分子庫
#回傳 [(分子, 原子數是否完全一樣), ...]
def candidates(counts):
    counts = {s: n for s, n in counts.items() if n > 0}
    if not counts:
        return [(m, False) for m in LIBRARY]
    found = []
    for m in LIBRARY:
        comp = composition(m["atoms"])
        if set(comp) == set(counts):
            found.append((m, comp == counts))
    #只選一種元素、一個原子: 加上「單一原子」
    if len(counts) == 1 and list(counts.values()) == [1]:
        s = list(counts)[0]
        atom = [[s, 0.0, 0.0, 0.0]]
        found.append(({"name": f"{NAMES[Z[s] - 1]} atom", "atoms": atom, "charge": 0,
                       "spin": default_spin(atom), "source": "Single atom (ground-state spin)"}, True))
    found.sort(key=lambda item: not item[1])
    return found


##############################################################################
# 第五段  PubChem (https://pubchem.ncbi.nlm.nih.gov)
##############################################################################

PUBCHEM = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"


def _get(url, timeout):
    request = urllib.request.Request(url, headers={"User-Agent": "pyscf-gui"})
    with urllib.request.urlopen(request, timeout=timeout) as response:
        return response.read().decode("utf-8")


#用化學式查 PubChem, 回傳 [{"cid", "name", "formula", "charge"}, ...] (CID 小的排前面, 通常是常見的分子)
#查不到回傳 []; 網路有問題時丟出 OSError
def pubchem_search(counts, max_results=20, timeout=20):
    text = formula(counts)
    try:
        data = json.loads(_get(f"{PUBCHEM}/compound/fastformula/{text}/cids/JSON", timeout))
    except urllib.error.HTTPError as error:
        if error.code == 404:                                # PubChem 沒有這個化學式
            return []
        raise
    cids = sorted(data.get("IdentifierList", {}).get("CID", []))[:2 * max_results]
    if not cids:
        return []
    url = (f"{PUBCHEM}/compound/cid/{','.join(map(str, cids))}"
           "/property/Title,MolecularFormula,Charge,IsotopeAtomCount/JSON")
    rows = json.loads(_get(url, timeout))["PropertyTable"]["Properties"]
    rows = [r for r in rows if not r.get("IsotopeAtomCount")]      # 不要同位素標記的 (例如含 D 的)
    return [{"cid": r["CID"], "name": r.get("Title", f"CID {r['CID']}"),
             "formula": r.get("MolecularFormula", text), "charge": int(r.get("Charge", 0))}
            for r in rows[:max_results]]


#下載 PubChem 的 3D 結構 (SDF 檔), 回傳 [[元素, x, y, z], ...]
#PubChem 沒有 3D 結構時 (例如鹽類、太大的分子) 回傳 None
def pubchem_atoms(cid, timeout=20):
    try:
        sdf = _get(f"{PUBCHEM}/compound/cid/{cid}/record/SDF?record_type=3d", timeout)
    except urllib.error.HTTPError as error:
        if error.code == 404:
            return None
        raise
    lines = sdf.splitlines()
    n_atoms = int(lines[3][:3])                               # 第 4 行的前 3 個字 = 原子數
    atoms = []
    for line in lines[4:4 + n_atoms]:
        parts = line.split()
        atoms.append([parts[3], float(parts[0]), float(parts[1]), float(parts[2])])
    return center(atoms)


##############################################################################
# 第六段  掃描用: 鍵長、鍵角、會跟著動的原子
##############################################################################

#原子的標籤: 元素 + 編號 (從 1 開始), 例如 O1, H2
def label(atoms, i):
    return f"{atoms[i][0]}{i + 1}"


#有鍵的原子對; 只有兩個原子時一定算有鍵 (例如 H2+ 的鍵比一般長)
def _bond_list(atoms):
    if len(atoms) == 2:
        return [(0, 1)]
    xyz = np.array([a[1:] for a in atoms], dtype=float)
    return find_bonds([a[0] for a in atoms], xyz)


#所有的鍵: [(i, j, 現在的鍵長 Å), ...]
def bonds(atoms):
    xyz = np.array([a[1:] for a in atoms], dtype=float)
    return [(i, j, float(np.linalg.norm(xyz[i] - xyz[j]))) for i, j in _bond_list(atoms)]


#所有的鍵角 (i-j-k, j 在中間): [(i, j, k, 現在的角度 度), ...]
def angles(atoms):
    xyz = np.array([a[1:] for a in atoms], dtype=float)
    neighbors = {i: [] for i in range(len(atoms))}
    for i, j in _bond_list(atoms):
        neighbors[i].append(j)
        neighbors[j].append(i)
    found = []
    for j in range(len(atoms)):
        nb = sorted(neighbors[j])
        for a in range(len(nb)):
            for b in range(a + 1, len(nb)):
                i, k = nb[a], nb[b]
                u, v = xyz[i] - xyz[j], xyz[k] - xyz[j]
                cos = u @ v / np.linalg.norm(u) / np.linalg.norm(v)
                found.append((i, j, k, float(np.degrees(np.arccos(np.clip(cos, -1, 1))))))
    return found


#拿掉 a-b 這根鍵之後, 和 b 連在一起的原子 (包含 b); a 也連得到 (在環上) 的話只動 b
def moving_atoms(atoms, a, b):
    links = [bond for bond in _bond_list(atoms) if set(bond) != {a, b}]
    side, todo = {b}, [b]
    while todo:
        x = todo.pop()
        for i, j in links:
            for p, q in [(i, j), (j, i)]:
                if p == x and q not in side:
                    side.add(q)
                    todo.append(q)
    if a in side:
        return [b]
    return sorted(side)


#座標的名稱, 例如 ("bond", 0, 1) -> "R(O1-H2)", ("angle", 1, 0, 2) -> "A(H2-O1-H3)"
def coordinate_name(atoms, coord):
    kind, *idx = coord
    text = "-".join(label(atoms, i) for i in idx)
    return f"R({text})" if kind == "bond" else f"A({text})"


#掃描座標的清單: [(名稱, coord, 現在的值), ...]; 鍵長在前, 鍵角在後
def scan_coordinates(atoms):
    items = [(coordinate_name(atoms, ("bond", i, j)), ["bond", i, j], r) for i, j, r in bonds(atoms)]
    items += [(coordinate_name(atoms, ("angle", i, j, k)), ["angle", i, j, k], a)
              for i, j, k, a in angles(atoms)]
    return items


##############################################################################
# 第七段  貼上的座標 (從 Avogadro 等程式複製過來)
##############################################################################

BOHR = 0.52917721092            # 1 Bohr = 0.529 Å

_NUMBER = re.compile(r"^[-+]?(\d+\.?\d*|\.\d+)([eEdD][-+]?\d+)?$")


def _is_number(token):
    return bool(_NUMBER.match(token))


def _to_float(token):
    return float(token.replace("d", "e").replace("D", "e"))


#原子的標籤 -> 元素 ("C1" -> "C", "cl" -> "Cl", "H12" -> "H"); "X" = 假原子 (Z-matrix 用); 不是元素回傳 None
def element_of(token):
    m = re.fullmatch(r"([A-Za-z]{1,2})[\d_]*", token)
    if not m:
        return None
    letters = m.group(1)
    if letters.lower() in ("x", "xx"):
        return "X"
    if len(letters) == 2:
        return letters.capitalize() if letters.capitalize() in Z else None
    return letters.upper() if letters.upper() in Z else None


#貼上的文字 -> {"atoms": [[元素, x, y, z], ...] (Å), "kind": "Cartesian" 或 "Z-matrix", "notes": [...]}
#unit = "Angstrom" 或 "Bohr" (貼上的座標的單位); 看不懂時丟出 ValueError("Line n: ...")
def parse_coordinates(text, unit="Angstrom"):
    lines = []
    bohr = unit.lower().startswith("b")
    notes = []
    for n, raw in enumerate(text.splitlines(), start=1):
        line = raw.split("!")[0].strip()
        if not line or line.startswith("#"):
            continue
        if line.lower().startswith("$coord"):              # Turbomole 的座標是 Bohr
            bohr = True
            notes.append(tr("Turbomole $coord block: read as Bohr."))
            continue
        if line.startswith("$"):
            continue
        lines.append((n, line))
    if not lines:
        raise ValueError(tr("Nothing to read yet."))

    #xyz 檔: 第一行是原子數, 第二行是註解
    if re.fullmatch(r"\d+", lines[0][1]) and len(lines) >= 2:
        count = int(lines[0][1])
        rest = lines[1:]
        if len(rest) > count:                              # 有註解行
            rest = rest[1:]
        lines = rest

    try:
        atoms, kind = _parse_cartesian(lines), "Cartesian"
    except ValueError as cartesian_error:
        try:
            atoms, kind = _parse_zmatrix(lines), "Z-matrix"
        except ValueError as zmatrix_error:
            #看起來比較像哪一種, 就回報那一種的錯誤
            first = lines[0][1].split()
            raise (zmatrix_error if len(first) == 1 else cartesian_error) from None
    if bohr and kind == "Cartesian":
        atoms = [[s, x * BOHR, y * BOHR, z * BOHR] for s, x, y, z in atoms]
    if bohr and kind == "Z-matrix":
        notes.append(tr("Bond lengths read as Bohr."))
    if not bohr:
        r = np.array([a[1:] for a in atoms], dtype=float)
        if len(atoms) > 1:
            d = min(np.linalg.norm(r[i] - r[j]) for i in range(len(r)) for j in range(i))
            if d < 0.4:
                notes.append(tr("Two atoms are only {d} Å apart. Wrong unit?", d=f"{d:.2f}"))
    return {"atoms": [[s, round(x, 8) + 0.0, round(y, 8) + 0.0, round(z, 8) + 0.0] for s, x, y, z in atoms],
            "kind": kind, "notes": notes}


#直角座標: 每一行一個原子, 認得這幾種寫法
#  元素 x y z                     (一般的 xyz, Avogadro 的 XYZ)
#  元素 原子序 x y z              (GAMESS)
#  元素 x 旗標 y 旗標 z 旗標       (MOPAC; 旗標 = 0 / 1)
#  原子序 x y z
#  x y z 元素                     (Turbomole)
def _parse_cartesian(lines):
    atoms = []
    for n, line in lines:
        tokens = [t for t in re.split(r"[\s,]+", line) if t]
        symbol, numbers = None, []
        for i, t in enumerate(tokens):
            if _is_number(t):
                numbers.append(_to_float(t))
            elif symbol is None and element_of(t):
                symbol = element_of(t)
            else:
                raise ValueError(tr("Line {n}: cannot read '{token}' in '{line}'.", n=n, token=t, line=line))
        if symbol is None and numbers and numbers[0].is_integer() and 1 <= numbers[0] <= len(SYMBOLS) \
                and len(numbers) == 4:
            symbol, numbers = SYMBOLS[int(numbers[0]) - 1], numbers[1:]
        if symbol is None:
            raise ValueError(tr("Line {n}: no element in '{line}'.", n=n, line=line))
        if len(numbers) == 3:
            xyz = numbers
        elif len(numbers) == 4 and symbol != "X" and numbers[0] == Z[symbol]:
            xyz = numbers[1:]
        elif len(numbers) == 6 and all(numbers[k] in (0, 1, -1) for k in (1, 3, 5)):
            xyz = numbers[0::2]
        else:
            raise ValueError(tr("Line {n}: expected 'element x y z', got '{line}'.", n=n, line=line))
        atoms.append([symbol, *xyz])
    if any(a[0] == "X" for a in atoms):
        atoms = [a for a in atoms if a[0] != "X"]
    if not atoms:
        raise ValueError(tr("No atoms found."))
    return atoms


#Z-matrix (內部座標):
#  O
#  H 1 0.96
#  H 1 0.96 2 104.5
#  C 1 1.5 2 109.5 3 120.0
#參考的原子可以寫編號 (從 1 開始) 或標籤 (例如 O1); 數值可以寫變數名稱, 變數在後面定義:
#  R1 = 0.96   或   R1 0.96   (Gaussian 的 Variables: 區塊)
#X = 假原子 (只用來定位, 最後會拿掉)
def _parse_zmatrix(lines):
    variables = {}
    atom_lines = []
    for n, line in lines:
        if line.rstrip(":").strip().lower() in ("variables", "constants"):
            continue
        tokens = [t for t in re.split(r"[\s,=]+", line) if t]
        if len(tokens) == 2 and _is_number(tokens[1]):     # 變數: "R1 = 0.96" 或 "R1 0.96"
            variables[tokens[0]] = _to_float(tokens[1])
            continue
        atom_lines.append((n, tokens, line))

    labels = []

    def ref(token, n, here):
        if _is_number(token) and float(token).is_integer():
            k = int(float(token))
        elif token in labels:
            k = labels.index(token) + 1
        else:
            raise ValueError(tr("Line {n}: unknown atom '{token}'.", n=n, token=token))
        if not 1 <= k < here:
            raise ValueError(tr("Line {n}: atom {token} must be defined on an earlier line.", n=n, token=token))
        return k

    def value(token, n):
        sign = -1.0 if token.startswith("-") else 1.0
        name = token.lstrip("+-")
        if _is_number(token):
            return _to_float(token)
        if name in variables:
            return sign * variables[name]
        raise ValueError(tr("Line {n}: variable '{name}' has no value.", n=n, name=name))

    rows = []
    for here, (n, tokens, line) in enumerate(atom_lines, start=1):
        symbol = element_of(tokens[0])
        if symbol is None:
            raise ValueError(tr("Line {n}: no element in '{line}'.", n=n, line=line))
        allowed = {1: [1], 2: [3], 3: [5, 7]}.get(here, [7])      # 第 1 個原子只有元素, 第 2 個 + 鍵長, ...
        if len(tokens) not in allowed:
            raise ValueError(tr("Line {n}: atom {here} needs {count} values after the element, got '{line}'.",
                                n=n, here=here, count=allowed[0] - 1, line=line))
        row = [symbol]
        for k in range(1, len(tokens), 2):
            row.append(ref(tokens[k], n, here))
            row.append(value(tokens[k + 1], n))
        rows.append(tuple(row))
        labels.append(tokens[0])
    if not rows:
        raise ValueError(tr("No atoms found."))
    #zmatrix() 會把座標移到中心; 假原子算完再拿掉
    atoms = zmatrix(rows)
    return [a for a in atoms if a[0] != "X"]
