##########
# 依照勾選的選項寫出 PySCF 輸入檔 (PySCF GUI 的 New file 用)
#
# build_input(options) 回傳輸入檔的文字, options 是一個 dict:
#   job         "single" (單一結構) 或 "scan" (掃描)
#   scan_vars   掃描的變數, 最多 3 個: [[名稱, 起點, 終點, 點數, 座標], ...]; 名稱空白 = 不用; 點數 1 = 固定
#               座標 (有選分子時才用): ["bond", i, j] = 鍵長 (Å), ["angle", i, j, k] = 鍵角 (度); 原子編號從 0 開始
#   molecule    週期表選的分子 (molecule_library 的格式: name, atoms, charge, spin, source);
#               None = 用水分子當範例 (自己在編輯區改)
#   method      "HF", "DFT", "MP2", "CCSD", "CCSD(T)", "CASSCF"
#   reference   "R" (閉殼層), "U" (開殼層, 非限制; 不能配 CASSCF), "RO" (開殼層, 限制; 不能配 MP2/CCSD)
#   xc          DFT 的泛函, 例如 "b3lyp"
#   ncas, nelecas   CASSCF 的活性軌域數、活性電子數
#   以下是 True/False:
#   energy_ev, energy_kcal, energy_cm   能量另外印成 eV / kcal/mol / cm^-1 (Hartree 一定會印)
#   orbitals      印軌域能量 + HOMO/LUMO
#   mulliken      印 Mulliken 電荷
#   dipole        印偶極矩
#   cas_occ       印 CASSCF 自然軌域佔據數 (只有 CASSCF)
#   save_energy   能量存成 輸入檔名_energy.txt                 (掃描時不用: 一定會存 輸入檔名_scan.csv)
#   save_xyz      結構存成 輸入檔名.xyz                        (掃描時不用勾: 一定把所有結構存成 輸入檔名_scan.xyz)
#   save_molden   軌域存成 輸入檔名.molden (可以用 Jmol / Avogadro 看軌域)   (掃描時不能用)
#   save_chk      存 checkpoint 檔 輸入檔名.chk (之後可以拿來接著算)          (掃描時不能用)
#   optimize      先做結構最佳化 (geomeTRIC), 第二段、第三段用最佳化後的結構   (掃描時不能用; 不能配 CCSD(T))
#
# 程式分成五段:
#   第一段  預設選項 + 選項檢查
#   第二段  單一結構: 第一段 分子 (固定的範例, 照教材自己改)
#   第三段  單一結構: 第二段 計算方法
#   第四段  單一結構: 第三段 結果
#   第五段  掃描 (分子寫成函數, 每個結構都算一次, 結果一點一行存成 csv)
#   第六段  週期表選的分子: 座標、基底、掃描時改鍵長 / 鍵角
##########


import molecule_library
from i18n import tr


##############################################################################
# 第一段  預設選項 + 選項檢查
##############################################################################

METHODS = ["HF", "DFT", "MP2", "CCSD", "CCSD(T)", "CASSCF"]
REFERENCES = {"R": "Restricted (closed shell)",
              "U": "Unrestricted (open shell)",
              "RO": "Restricted open shell"}
FUNCTIONALS = ["b3lyp", "pbe", "pbe0", "b97-d", "wb97x-d", "m06-2x", "tpss", "lda"]

DEFAULT_OPTIONS = {
    "job": "scan",
    "scan_vars": [["R1", 0.80, 1.20, 9], ["R2", 0.97, 0.97, 1], ["THETA", 104.5, 104.5, 1]],
    "method": "HF", "reference": "R", "xc": "b3lyp", "ncas": 6, "nelecas": 8,
    "energy_ev": False, "energy_kcal": False, "energy_cm": False,
    "orbitals": False, "mulliken": False, "dipole": False, "cas_occ": False,
    "save_energy": False, "save_xyz": False, "save_molden": False, "save_chk": False,
    "molecule": None, "optimize": False,
}

POST_HF = ["MP2", "CCSD", "CCSD(T)"]
SCAN_ONLY_OFF = ["save_energy", "save_molden", "save_chk", "optimize"]      # 掃描時不能勾的


#選項的組合有問題的話回傳說明文字, 沒問題回傳 None
def check_options(options):
    opt = dict(DEFAULT_OPTIONS)
    opt.update(options)
    if opt["method"] in POST_HF and opt["reference"] == "RO":
        return tr("{method} needs a Restricted or Unrestricted reference.", method=opt["method"])
    if opt["method"] == "CASSCF" and opt["reference"] == "U":
        return tr("CASSCF needs a Restricted or Restricted open shell reference.")
    if opt["method"] == "DFT" and not opt["xc"].strip():
        return tr("Choose a DFT functional.")
    if opt["method"] == "CASSCF" and (opt["ncas"] < 1 or opt["nelecas"] < 1):
        return tr("CASSCF needs at least 1 active orbital and 1 active electron.")
    #PySCF 的 CCSD(T) 梯度拿去最佳化, 實測停在 CCSD 的最低點 (不是 CCSD(T) 的), 所以不給用
    if opt["optimize"] and opt["job"] == "single" and opt["method"] == "CCSD(T)":
        return tr("Geometry optimization cannot use CCSD(T); optimize with CCSD instead.")
    if opt["molecule"]:
        problem = check_molecule(opt)
        if problem:
            return problem
    if opt["job"] == "scan":
        return check_scan_vars(opt["scan_vars"], opt["molecule"])
    return None


#選了分子時: 電子數和 spin 要合得起來; CASSCF 的活性電子不能比全部電子多
def check_molecule(opt):
    mol = opt["molecule"]
    n = molecule_library.electrons(mol["atoms"], mol["charge"])
    if n < 1:
        return tr("{name}: charge {charge} leaves no electrons.", name=mol["name"], charge=mol["charge"])
    if mol["spin"] > n or (n - mol["spin"]) % 2:
        return tr("{name}: {n} electrons cannot have spin = {spin} (use {a}, {b}, ...).",
                  name=mol["name"], n=n, spin=mol["spin"], a=n % 2, b=n % 2 + 2)
    if opt["method"] == "CASSCF":
        if opt["nelecas"] > n:
            return tr("CASSCF: {nelecas} active electrons, but the molecule has only {n}.", nelecas=opt["nelecas"], n=n)
        if opt["nelecas"] > 2 * opt["ncas"]:
            return tr("CASSCF: {ncas} active orbitals hold at most {max} electrons.", ncas=opt["ncas"], max=2 * opt["ncas"])
        if (opt["nelecas"] - mol["spin"]) % 2:
            if mol["spin"] % 2:
                return tr("CASSCF: with spin = {spin}, the number of active electrons must be odd.", spin=mol["spin"])
            return tr("CASSCF: with spin = {spin}, the number of active electrons must be even.", spin=mol["spin"])
    return None


#掃描變數: 名稱要是合法的 Python 變數名稱、不能重複; 點數至少 1; 至少一個變數有 2 個點以上
#有選分子時, 每個用到的變數都要選一個鍵長或鍵角, 數值要合理
def check_scan_vars(scan_vars, molecule=None):
    import keyword
    names = []
    for row in scan_vars:
        name, start, end, points = row[:4]
        coord = row[4] if len(row) > 4 else None
        name = str(name).strip()
        if not name:
            continue
        if not name.isidentifier() or keyword.iskeyword(name):
            return tr("'{name}' cannot be a variable name (use letters, digits, _).", name=name)
        if name in names:
            return tr("Variable name '{name}' is used twice.", name=name)
        names.append(name)
        if not isinstance(points, int) or points < 1:
            return tr("{name}: points must be a whole number >= 1.", name=name)
        if not all(isinstance(v, (int, float)) for v in (start, end)):
            return tr("{name}: start and end must be numbers.", name=name)
        if molecule:
            if not coord:
                return tr("{name}: choose which bond or angle it is.", name=name)
            if coord[0] == "bond" and min(start, end) <= 0:
                return tr("{name}: a bond length must be > 0.", name=name)
            if coord[0] == "angle" and not (0 < min(start, end) and max(start, end) <= 180):
                return tr("{name}: an angle must be between 0 and 180 degrees.", name=name)
    if not names:
        return tr("Give at least one scan variable a name.")
    if all(int(row[3]) == 1 for row in scan_vars if str(row[0]).strip()):
        return tr("At least one variable needs more than 1 point.")
    return None


##############################################################################
# 第二段  第一段 分子
##############################################################################

def molecule_part(opt=None):
    if opt and opt["molecule"]:
        return picked_molecule_part(opt["molecule"])
    return '''# 第一段  分子 (怎麼寫請看 Molecule guide)
mol = gto.M(
    atom="""
O    0.000000    0.000000    0.000000
H    0.754000    0.587000    0.000000
H   -0.754000    0.587000    0.000000
""",                      # 每一行: 元素 x y z  <--
    unit="Angstrom",      # 座標單位: "Angstrom" 或 "Bohr"
    basis="cc-pvdz",      # 基底, 例如 "sto-3g", "6-31g*", "cc-pvdz", "aug-cc-pvtz"  <--
    charge=0,             # 總電荷  <--
    spin=0,               # 未成對電子數 = 2S (不是 2S+1); 電子數是偶數時 spin 要是偶數  <--
    symmetry=False,       # 要不要用分子對稱性
    verbose=4,            # 輸出多詳細 (0 = 不印, 4 = 一般, 9 = 最多)
)
'''


##############################################################################
# 第三段  第二段 計算方法
##############################################################################

#第二段的程式碼; 算完之後:
#  mf      = HF 或 DFT 的結果 (後面的方法都從它開始)
#  energy  = 最後的總能量
#  dm      = 用來算電荷 / 偶極矩的密度矩陣
def method_part(opt):
    method, ref = opt["method"], opt["reference"]
    names = {"R": "閉殼層", "U": "開殼層, 非限制", "RO": "開殼層, 限制"}
    lines = ["# 第二段  計算方法"]

    if opt["save_chk"]:
        chk = "mf.chkfile = f\"{NAME}.chk\"   # checkpoint 檔, 之後可以拿來接著算"
    else:
        chk = None

    if method == "DFT":
        lines.append(f"mf = dft.{ref}KS(mol)          # {ref}KS = {names[ref]}")
        lines.append(f"mf.xc = \"{opt['xc'].strip()}\"            # 泛函")
    else:
        lines.append(f"mf = scf.{ref}HF(mol)          # {ref}HF = {names[ref]}")
    if chk:
        lines.append(chk)
    lines.append("mf.kernel()")

    if method in ("HF", "DFT"):
        lines.append("energy = mf.e_tot")
        lines.append("dm = mf.make_rdm1()")
    elif method == "MP2":
        lines += ["",
                  "pt = mp.MP2(mf)                # MP2 從 HF 的結果開始",
                  "pt.kernel()",
                  "energy = pt.e_tot",
                  "dm = mf.make_rdm1()            # 電荷 / 偶極矩用 HF 的密度"]
    elif method in ("CCSD", "CCSD(T)"):
        lines += ["",
                  "cc_calc = cc.CCSD(mf)          # CCSD 從 HF 的結果開始",
                  "cc_calc.kernel()",
                  "energy = cc_calc.e_tot"]
        if method == "CCSD(T)":
            lines += ["e_t = cc_calc.ccsd_t()         # (T) 修正",
                      "energy = cc_calc.e_tot + e_t"]
        lines.append("dm = mf.make_rdm1()            # 電荷 / 偶極矩用 HF 的密度")
    elif method == "CASSCF":
        lines += ["",
                  f"mc = mcscf.CASSCF(mf, {opt['ncas']}, {opt['nelecas']})   "
                  f"# {opt['ncas']} 個活性軌域, {opt['nelecas']} 個活性電子",
                  "mc.kernel()",
                  "energy = mc.e_tot",
                  "dm = mc.make_rdm1()            # 電荷 / 偶極矩用 CASSCF 的密度"]
    return "\n".join(lines) + "\n"


##############################################################################
# 第四段  第三段 結果
##############################################################################

def result_part(opt):
    method, ref = opt["method"], opt["reference"]
    lines = ["# 第三段  結果", "print()", "print(\"========== Results ==========\")"]

    #能量
    label = method if method != "DFT" else f"DFT({opt['xc'].strip()})"
    if method in POST_HF + ["CASSCF"]:
        lines.append("print(f\"HF energy          = {mf.e_tot:.10f} Hartree\")")
    lines.append(f"print(f\"{label + ' energy':<18} = {{energy:.10f}} Hartree\")")
    if opt["energy_ev"]:
        lines.append("print(f\"                   = {energy * nist.HARTREE2EV:.6f} eV\")")
    if opt["energy_kcal"]:
        lines.append("print(f\"                   = {energy * 627.509474:.6f} kcal/mol\")")
    if opt["energy_cm"]:
        lines.append("print(f\"                   = {energy * nist.HARTREE2WAVENUMBER:.4f} cm^-1\")")

    #結構最佳化的結果: 有沒有收斂、最後的座標、鍵長怎麼變
    if opt["optimize"]:
        lines += ["", "#結構最佳化的結果",
                  "print()",
                  "print(\"Geometry optimization:\", \"converged\" if opt_converged else \"NOT converged (stopped after maxsteps)\")",
                  "xyz0 = mol_start.atom_coords(unit=\"Angstrom\")",
                  "xyz = mol.atom_coords(unit=\"Angstrom\")",
                  "print(\"Optimized geometry (Angstrom):\")",
                  "for i in range(mol.natm):",
                  "    print(f\"  {mol.atom_symbol(i):<3} {xyz[i, 0]:12.6f} {xyz[i, 1]:12.6f} {xyz[i, 2]:12.6f}\")",
                  "print(\"Distances under 2 Angstrom (start -> optimized):\")",
                  "for i in range(mol.natm):",
                  "    for j in range(i + 1, mol.natm):",
                  "        d = np.linalg.norm(xyz[i] - xyz[j])",
                  "        if d < 2.0:",
                  "            d0 = np.linalg.norm(xyz0[i] - xyz0[j])",
                  "            print(f\"  {mol.atom_symbol(i)}{i + 1}-{mol.atom_symbol(j)}{j + 1}   {d0:.6f} -> {d:.6f}\")"]

    #軌域能量 (HF / DFT 的軌域); 開殼層非限制時印 alpha 軌域
    if opt["orbitals"]:
        lines += ["", "#軌域能量 (Hartree) 和 HOMO / LUMO"]
        if ref == "U":
            lines += ["mo_e, mo_occ = mf.mo_energy[0], mf.mo_occ[0]    # alpha 軌域"]
        else:
            lines += ["mo_e, mo_occ = mf.mo_energy, mf.mo_occ"]
        lines += ["print()",
                  "print(\"Orbital energies (Hartree):\")",
                  "for i, (e, occ) in enumerate(zip(mo_e, mo_occ), start=1):",
                  "    print(f\"  {i:4d}  occ {occ:3.1f}  {e:14.6f}\")",
                  "homo = mo_e[mo_occ > 0].max()",
                  "lumo = mo_e[mo_occ == 0].min() if (mo_occ == 0).any() else float(\"nan\")",
                  "print(f\"HOMO = {homo:.6f} Hartree,  LUMO = {lumo:.6f} Hartree,  \"",
                  "      f\"gap = {(lumo - homo) * nist.HARTREE2EV:.4f} eV\")"]

    if opt["mulliken"]:
        lines += ["", "#Mulliken 電荷",
                  "pop, charges = mf.mulliken_pop(dm=dm, verbose=0)",
                  "print()",
                  "print(\"Mulliken charges:\")",
                  "for i in range(mol.natm):",
                  "    print(f\"  {i + 1:3d} {mol.atom_symbol(i):<3} {charges[i]:10.6f}\")"]

    if opt["dipole"]:
        lines += ["", "#偶極矩 (Debye)",
                  "dip = mf.dip_moment(dm=dm, verbose=0)",
                  "print()",
                  "print(f\"Dipole moment (Debye): x = {dip[0]:.6f}, y = {dip[1]:.6f}, z = {dip[2]:.6f}, \"",
                  "      f\"total = {np.linalg.norm(dip):.6f}\")"]

    if opt["cas_occ"] and method == "CASSCF":
        lines += ["", "#CASSCF 活性空間的自然軌域佔據數 (活性空間 1-RDM 的固有值, 大到小)",
                  "casdm1 = mc.fcisolver.make_rdm1(mc.ci, mc.ncas, mc.nelecas)",
                  "nat_occ = np.linalg.eigvalsh(casdm1)[::-1]",
                  "print()",
                  "print(\"CASSCF natural occupations:\", np.round(nat_occ, 6))"]

    #存檔 (檔名 = 輸入檔名; 放在輸出資料夾)
    saves = []
    if opt["save_energy"]:
        saves += ["with open(f\"{NAME}_energy.txt\", \"w\") as f:",
                  "    f.write(\"# method, energy (Hartree)\\n\")",
                  f"    f.write(f\"{label}, {{energy:.10f}}\\n\")",
                  "print(f\"Saved {NAME}_energy.txt\")"]
    if opt["save_xyz"]:
        saves += ["mol.tofile(f\"{NAME}.xyz\", format=\"xyz\")",
                  "print(f\"Saved {NAME}.xyz\")"]
    if opt["save_molden"]:
        if method == "CASSCF":
            saves += ["molden.from_mcscf(mc, f\"{NAME}.molden\")     # CASSCF 的自然軌域"]
        else:
            saves += ["molden.from_scf(mf, f\"{NAME}.molden\")       # HF / DFT 的軌域"]
        saves += ["print(f\"Saved {NAME}.molden\")"]
    if opt["save_chk"]:
        saves += ["print(f\"Saved {NAME}.chk\")"]
    if saves:
        lines += ["", "#存檔 (檔名 = 輸入檔名, 放在輸出資料夾)", "print()"] + saves
    return "\n".join(lines) + "\n"


#需要 import 的東西
def import_part(opt):
    method = opt["method"]
    modules = ["gto", "dft"] if method == "DFT" else ["gto", "scf"]
    if method == "MP2":
        modules.append("mp")
    if method in ("CCSD", "CCSD(T)"):
        modules.append("cc")
    if method == "CASSCF":
        modules.append("mcscf")
    #只 import 用得到的 (沒用到的 import 檢查時會出現警告)
    saving = any(opt[k] for k in ["save_energy", "save_xyz", "save_molden", "save_chk", "optimize"])
    use_np = opt["dipole"] or (opt["cas_occ"] and method == "CASSCF") or opt["optimize"]
    use_nist = opt["energy_ev"] or opt["energy_cm"] or opt["orbitals"]
    lines = []
    if saving:
        lines += ["from pathlib import Path", ""]
    if use_np:
        lines.append("import numpy as np")
    lines.append(f"from pyscf import {', '.join(modules)}")
    if use_nist:
        lines.append("from pyscf.data import nist")
    if opt["save_molden"]:
        lines.append("from pyscf.tools import molden")
    if opt["optimize"]:
        lines.append("from pyscf.geomopt import geometric_solver    # 結構最佳化 (需要 pip install geometric)")
    if saving:
        lines += ["", "NAME = Path(__file__).stem      # 輸入檔名 (不含副檔名), 存檔時用"]
    return "\n".join(lines) + "\n"


def build_input(options):
    opt = dict(DEFAULT_OPTIONS)
    opt.update(options)
    if opt["job"] == "scan":
        return build_scan_input(opt)
    method = opt["method"] if opt["method"] != "DFT" else f"DFT ({opt['xc'].strip()})"
    if opt["method"] == "CASSCF":
        method = f"CASSCF({opt['nelecas']},{opt['ncas']})"
    header = ("##########\n"
              f"# PySCF 輸入檔: {method}\n"
              "# 第一段 分子 要自己改 (標了 <-- 的地方); 第二段、第三段是 New file 時勾選產生的\n"
              "##########\n")
    if opt["molecule"]:
        header = header.replace("第一段 分子 要自己改 (標了 <-- 的地方)", f"第一段 分子 = {molecule_title(opt['molecule'])}")
    parts = [header + import_part(opt), molecule_part(opt), method_part(opt), result_part(opt)]
    if opt["optimize"]:
        parts[0] = parts[0].replace("# PySCF 輸入檔: ", "# PySCF 輸入檔: 結構最佳化 + ", 1)
        parts.insert(2, optimize_part(opt))
    return "\n\n".join(parts)


#第 1.5 段 結構最佳化: 用和第二段一樣的方法算梯度; 最佳化完把 mol 換成新的結構, 第二段、第三段都用它
def optimize_part(opt):
    ref, xc = opt["reference"], opt["xc"].strip()
    hf = f"scf.{ref}HF(mol)"
    expr = {"HF": hf,
            "DFT": f"dft.{ref}KS(mol).set(xc=\"{xc}\")",
            "MP2": f"mp.MP2({hf})",
            "CCSD": f"cc.CCSD({hf})",
            "CASSCF": f"mcscf.CASSCF({hf}, {opt['ncas']}, {opt['nelecas']})"}[opt["method"]]
    lines = ["# 第 1.5 段  結構最佳化 (geomeTRIC)",
             "#從第一段的結構開始, 一直移動原子直到能量最低 (梯度 = 0); 用的方法和第二段一樣",
             "#最佳化完之後 mol 換成最佳化後的結構, 下面第二段、第三段都用它",
             "mol_start = mol                     # 起始結構 (第三段比較鍵長用)",
             f"opt_method = {expr}",
             "",
             "#每一步的結構和能量存到 輸入檔名_opt.xyz (多個結構的 xyz 檔; App 的「結果圖」用它做動畫和能量曲線)",
             "opt_steps = open(f\"{NAME}_opt.xyz\", \"w\")",
             "def save_step(envs):",
             "    step, m, energy = envs[\"self\"].cycle, envs[\"mol\"], envs[\"energy\"]",
             "    grad = np.linalg.norm(envs[\"gradients\"])          # 梯度大小 (Hartree/Bohr); 收斂時接近 0",
             "    xyz = m.atom_coords(unit=\"Angstrom\")",
             "    opt_steps.write(f\"{m.natm}\\nstep = {step}, E = {energy:.10f} Hartree, |grad| = {grad:.6f}\\n\")",
             "    for i in range(m.natm):",
             "        opt_steps.write(f\"{m.atom_symbol(i):<3} {xyz[i, 0]:14.8f} {xyz[i, 1]:14.8f} {xyz[i, 2]:14.8f}\\n\")",
             "    opt_steps.flush()",
             "    print(f\"Optimization step {step}:  E = {energy:.10f} Hartree,  |grad| = {grad:.6f}\", flush=True)",
             "",
             "try:",
             "    opt_converged, mol = geometric_solver.kernel(opt_method, maxsteps=100,   # 最多走 100 步  <--",
             "                                                 callback=save_step)",
             "except RuntimeError as err:",
             "    #最佳化的某一步, SCF / 後續方法本身沒收斂 (常見原因: 起始結構差太多、活性空間不合適)",
             "    if \"not converged\" not in str(err):",
             "        raise",
             "    raise SystemExit(\"Geometry optimization stopped: the energy calculation did not converge at one step.\\n\"",
             "                     \"Try a better starting structure, or (CASSCF) another active space.\")",
             "opt_steps.close()",
             "print(f\"Saved {NAME}_opt.xyz  (structure of every optimization step)\")"]
    return "\n".join(lines) + "\n"


##############################################################################
# 第五段  掃描
##############################################################################

#數字寫成短的樣子: 0.8 -> 0.8, 104.5 -> 104.5, 9 -> 9
def num(x):
    return f"{x:g}" if isinstance(x, float) else str(x)


#用到的掃描變數 (名稱不是空白的), 保留在第幾列 (第 0 列 = 鍵長 1, 第 1 列 = 鍵長 2, 第 2 列 = 鍵角)
def used_scan_vars(opt):
    return [(i, str(row[0]).strip(), row[1], row[2], row[3])
            for i, row in enumerate(opt["scan_vars"]) if str(row[0]).strip()]


#第一段: 掃描的變數 + 「給變數的值 -> 分子」的函數
#範例是水分子: 第 1 列 = O-H1 鍵長, 第 2 列 = O-H2 鍵長, 第 3 列 = H-O-H 鍵角; 沒用到的列用固定值
def scan_molecule_part(opt):
    if opt["molecule"]:
        return picked_scan_molecule_part(opt)
    used = used_scan_vars(opt)
    lines = ["# 第一段  分子 (掃描的寫法請看 Molecule guide)", "",
             "#掃描的變數: np.linspace(起點, 終點, 點數); 點數 = 1 就是固定不動  <--",
             "SCAN = {"]
    for _, name, start, end, points in used:
        fixed = "      # 固定" if points == 1 else ""
        lines.append(f"    \"{name}\": np.linspace({num(start)}, {num(end)}, {points}),{fixed}")
    lines.append("}")

    by_row = {row: name for row, name, *_ in used}
    bond1 = by_row.get(0, "0.97")
    bond2 = by_row.get(1, "0.97")
    angle = by_row.get(2, "104.5")
    args = ", ".join(name for _, name, *_ in used)
    lines += ["", "",
              "#給一組變數的值, 建立這個結構的分子  <--",
              f"#範例是水分子: {bond1}、{bond2} = 兩個 O-H 鍵長 (Å), {angle} = H-O-H 鍵角 (度)",
              "#換成自己的分子時: 改 atom 裡的座標怎麼用變數算出來",
              f"def build_molecule({args}):",
              f"    half = np.radians({angle} / 2)",
              "    return gto.M(",
              "        atom=[(\"O\", (0.0, 0.0, 0.0)),",
              f"              (\"H\", ( {bond1} * np.sin(half), {bond1} * np.cos(half), 0.0)),",
              f"              (\"H\", (-{bond2} * np.sin(half), {bond2} * np.cos(half), 0.0))],",
              "        unit=\"Angstrom\",      # 座標單位: \"Angstrom\" 或 \"Bohr\"",
              "        basis=\"cc-pvdz\",      # 基底  <--",
              "        charge=0,             # 總電荷  <--",
              "        spin=0,               # 未成對電子數 = 2S (不是 2S+1)  <--",
              "        symmetry=False,       # 掃描時建議 False (結構一變, 對稱性也會變)",
              "        verbose=0,            # 掃描時建議 0, 不然每一點都會印一大段",
              "    )"]
    return "\n".join(lines) + "\n"


#第二段: 「分子 -> 計算結果」的函數, 每個結構呼叫一次
#prev = 上一個結構的結果, 拿來當起始猜測
def scan_method_part(opt):
    method, ref = opt["method"], opt["reference"]
    names = {"R": "閉殼層", "U": "開殼層, 非限制", "RO": "開殼層, 限制"}
    lines = ["# 第二段  計算方法 (每一個結構都做一次)", "",
             "#prev = 上一個結構的結果 (第一點是 None), 拿來當這一點的起始猜測:",
             "#       收斂比較快, 也比較不會跳到另一個解",
             "def calculate(mol, prev):"]
    if method == "DFT":
        lines += [f"    mf = dft.{ref}KS(mol)          # {ref}KS = {names[ref]}",
                  f"    mf.xc = \"{opt['xc'].strip()}\"            # 泛函"]
    else:
        lines.append(f"    mf = scf.{ref}HF(mol)          # {ref}HF = {names[ref]}")
    lines += ["    mf.kernel(dm0=prev[\"mf\"].make_rdm1() if prev else None)",
              "    result = {\"mol\": mol, \"mf\": mf, \"converged\": mf.converged}"]

    if method in ("HF", "DFT"):
        lines += ["    result[\"energy\"] = mf.e_tot",
                  "    result[\"dm\"] = mf.make_rdm1()"]
    elif method == "MP2":
        lines += ["",
                  "    pt = mp.MP2(mf)                # MP2 從 HF 的結果開始",
                  "    pt.kernel()",
                  "    result[\"energy\"] = pt.e_tot",
                  "    result[\"dm\"] = mf.make_rdm1()    # 電荷 / 偶極矩用 HF 的密度"]
    elif method in ("CCSD", "CCSD(T)"):
        lines += ["",
                  "    cc_calc = cc.CCSD(mf)          # CCSD 從 HF 的結果開始",
                  "    cc_calc.kernel()",
                  "    result[\"converged\"] = mf.converged and cc_calc.converged"]
        if method == "CCSD(T)":
            lines += ["    result[\"energy\"] = cc_calc.e_tot + cc_calc.ccsd_t()   # 加上 (T) 修正"]
        else:
            lines += ["    result[\"energy\"] = cc_calc.e_tot"]
        lines += ["    result[\"dm\"] = mf.make_rdm1()    # 電荷 / 偶極矩用 HF 的密度"]
    elif method == "CASSCF":
        lines += ["",
                  f"    mc = mcscf.CASSCF(mf, {opt['ncas']}, {opt['nelecas']})   "
                  f"# {opt['ncas']} 個活性軌域, {opt['nelecas']} 個活性電子",
                  "    #起始軌域: 上一點的 CASSCF 軌域, 投影到這一點的結構上",
                  "    mo0 = mcscf.project_init_guess(mc, prev[\"mc\"].mo_coeff, prev[\"mol\"]) if prev else None",
                  "    mc.kernel(mo0)",
                  "    result[\"mc\"] = mc",
                  "    result[\"converged\"] = mf.converged and mc.converged",
                  "    result[\"energy\"] = mc.e_tot",
                  "    result[\"dm\"] = mc.make_rdm1()    # 電荷 / 偶極矩用 CASSCF 的密度"]
    lines.append("    return result")
    return "\n".join(lines) + "\n"


#第三段: 掃描的迴圈 + 每一點的結果寫成 csv 的一行
def scan_result_part(opt):
    method, ref = opt["method"], opt["reference"]
    L = ["# 第三段  掃描 + 結果", "",
         "#所有變數值的組合 (多個變數時: 最後一個變數變得最快)",
         "names = list(SCAN)",
         "points = list(itertools.product(*SCAN.values()))",
         "print(f\"Scan: {len(points)} points\")",
         "",
         "#每算完一點就寫一行到 輸入檔名_scan.csv (逗號分隔, 第一行 # 開頭是欄位名稱)",
         "#中途停掉的話, 已經算完的點也會留下來",
         "table = open(f\"{NAME}_scan.csv\", \"w\")",
         "trajectory = open(f\"{NAME}_scan.xyz\", \"w\")     # 每一點的結構 (多個結構的 xyz 檔; App 的「結果圖」用)"]
    L += ["prev = None",
          "for n, values in enumerate(points, start=1):",
          "    mol = build_molecule(*values)",
          "    result = calculate(mol, prev)",
          "    energy = result[\"energy\"]",
          "",
          "    #這一點要存的欄位",
          "    row = dict(zip(names, values))"]
    if method in POST_HF + ["CASSCF"]:
        L.append("    row[\"E_HF (Hartree)\"] = result[\"mf\"].e_tot")
    L.append("    row[\"E (Hartree)\"] = energy")
    if opt["energy_ev"]:
        L.append("    row[\"E (eV)\"] = energy * nist.HARTREE2EV")
    if opt["energy_kcal"]:
        L.append("    row[\"E (kcal/mol)\"] = energy * 627.509474")
    if opt["energy_cm"]:
        L.append("    row[\"E (cm-1)\"] = energy * nist.HARTREE2WAVENUMBER")
    if opt["orbitals"]:
        if ref == "U":
            L.append("    mo_e, mo_occ = result[\"mf\"].mo_energy[0], result[\"mf\"].mo_occ[0]   # alpha 軌域")
        else:
            L.append("    mo_e, mo_occ = result[\"mf\"].mo_energy, result[\"mf\"].mo_occ")
        L += ["    row[\"HOMO (Hartree)\"] = mo_e[mo_occ > 0].max()",
              "    row[\"LUMO (Hartree)\"] = mo_e[mo_occ == 0].min() if (mo_occ == 0).any() else float(\"nan\")"]
    if opt["mulliken"]:
        L += ["    charges = result[\"mf\"].mulliken_pop(dm=result[\"dm\"], verbose=0)[1]   # Mulliken 電荷",
              "    for i in range(mol.natm):",
              "        row[f\"q{i + 1}_{mol.atom_symbol(i)}\"] = charges[i]"]
    if opt["dipole"]:
        L += ["    dip = result[\"mf\"].dip_moment(dm=result[\"dm\"], verbose=0)",
              "    row[\"dipole (Debye)\"] = np.linalg.norm(dip)"]
    if opt["cas_occ"] and method == "CASSCF":
        L += ["    mc = result[\"mc\"]          # CASSCF 自然軌域佔據數 (活性空間 1-RDM 的固有值, 大到小)",
              "    casdm1 = mc.fcisolver.make_rdm1(mc.ci, mc.ncas, mc.nelecas)",
              "    for i, occ in enumerate(np.linalg.eigvalsh(casdm1)[::-1], start=1):",
              "        row[f\"occ{i}\"] = occ"]
    L += ["    row[\"converged\"] = int(result[\"converged\"])   # 1 = 收斂, 0 = 沒收斂",
          "",
          "    if n == 1:",
          "        table.write(\"# \" + \", \".join(row) + \"\\n\")",
          "    table.write(\", \".join(f\"{v:.10f}\" if isinstance(v, float) else str(v) for v in row.values()) + \"\\n\")",
          "    table.flush()"]
    #每一點的結構 (掃描時一定存; App 的「結果圖」用它對應能量曲線上的點)
    L += ["",
          "    #結構 (Å); 註解行寫變數的值和能量",
          "    xyz = mol.atom_coords(unit=\"Angstrom\")",
          "    trajectory.write(f\"{mol.natm}\\n\")",
          "    trajectory.write(\", \".join(f\"{k} = {v:.6f}\" for k, v in zip(names, values)) + f\", E = {energy:.10f} Hartree\\n\")",
          "    for i in range(mol.natm):",
          "        trajectory.write(f\"{mol.atom_symbol(i):<3} {xyz[i, 0]:14.8f} {xyz[i, 1]:14.8f} {xyz[i, 2]:14.8f}\\n\")",
          "    trajectory.flush()"]
    L += ["",
          "    shown = \", \".join(f\"{k} = {v:.4f}\" for k, v in zip(names, values))",
          "    note = \"\" if result[\"converged\"] else \"   (NOT converged)\"",
          "    print(f\"[{n}/{len(points)}]  {shown}   E = {energy:.10f} Hartree{note}\", flush=True)",
          "    prev = result",
          "",
          "table.close()",
          "print(f\"Saved {NAME}_scan.csv\")",
          "trajectory.close()",
          "print(f\"Saved {NAME}_scan.xyz\")"]
    return "\n".join(L) + "\n"


def scan_import_part(opt):
    method = opt["method"]
    modules = ["gto", "dft"] if method == "DFT" else ["gto", "scf"]
    if method == "MP2":
        modules.append("mp")
    if method in ("CCSD", "CCSD(T)"):
        modules.append("cc")
    if method == "CASSCF":
        modules.append("mcscf")
    lines = ["import itertools", "from pathlib import Path", "",
             "import numpy as np", f"from pyscf import {', '.join(modules)}"]
    if opt["energy_ev"] or opt["energy_cm"]:
        lines.append("from pyscf.data import nist")
    lines += ["", "NAME = Path(__file__).stem      # 輸入檔名 (不含副檔名), 存檔時用"]
    return "\n".join(lines) + "\n"


def build_scan_input(opt):
    for key in SCAN_ONLY_OFF:                       # 掃描時不能用的選項關掉
        opt[key] = False
    method = opt["method"] if opt["method"] != "DFT" else f"DFT ({opt['xc'].strip()})"
    if opt["method"] == "CASSCF":
        method = f"CASSCF({opt['nelecas']},{opt['ncas']})"
    n_points = 1
    for *_, points in used_scan_vars(opt):
        n_points *= points
    header = ("##########\n"
              f"# PySCF 輸入檔: 掃描 (scan), {method}, 共 {n_points} 個點\n"
              "# 第一段 分子 要自己改 (標了 <-- 的地方); 第二段、第三段是 New file 時勾選產生的\n"
              "##########\n")
    if opt["molecule"]:
        header = header.replace("第一段 分子 要自己改 (標了 <-- 的地方)", f"第一段 分子 = {molecule_title(opt['molecule'])}")
    return "\n\n".join([header + scan_import_part(opt), scan_molecule_part(opt),
                        scan_method_part(opt), scan_result_part(opt)])


##############################################################################
# 第六段  週期表選的分子
##############################################################################

#分子的名稱 + 化學式 (+ 電荷), 例如 "Water (H2O)", "Hydronium ion (H3O, charge +1)"
def molecule_title(mol):
    text = molecule_library.formula(molecule_library.composition(mol["atoms"]))
    if mol["charge"]:
        text += f", charge {mol['charge']:+d}"
    return f"{mol['name']} ({text})"


#基底: 原子序 <= 36 (到 Kr) 用 cc-pVDZ; 有更重的原子時用 def2-SVP + 有效核勢 (ECP)
def basis_lines(atoms, indent):
    heavy = any(molecule_library.Z[a[0]] > 36 for a in atoms)
    if heavy:
        return [f'{indent}basis="def2-svp",     # 基底 (有原子序 > 36 的原子, 用 def2 系列)  <--',
                f'{indent}ecp="def2-svp",       # 重原子的內層電子用有效核勢 (ECP) 取代']
    return [f'{indent}basis="cc-pvdz",      # 基底, 例如 "sto-3g", "6-31g*", "cc-pvdz", "aug-cc-pvtz"  <--']


#spin 的說明 (寫在 spin= 後面)
def spin_note(mol):
    n = molecule_library.electrons(mol["atoms"], mol["charge"])
    names = {0: "單重態", 1: "雙重態", 2: "三重態", 3: "四重態", 4: "五重態"}
    state = names.get(mol["spin"], f"{mol['spin'] + 1} 重態")
    return f"未成對電子數 = 2S; {n} 個電子 -> spin = {mol['spin']} ({state})"


def _source_lines(mol):
    lines = [f"#分子: {molecule_title(mol)}",
             f"#座標來源: {mol['source']}"]
    if "optimize" in mol["source"] or "PubChem" in mol["source"]:
        lines.append("#這組座標不是精確的平衡結構; 要準確的結構請先做結構最佳化")
    if mol["spin"] and "Built-in" not in mol["source"]:
        lines.append("#spin 是依電子數的奇偶自動判斷的 (最低的可能); 不確定基態時請查文獻  <--")
    return lines


#單一結構的第一段: 直接寫座標
def picked_molecule_part(mol):
    atoms = mol["atoms"]
    lines = ["# 第一段  分子 (怎麼寫請看 Molecule guide)"] + _source_lines(mol)
    lines += ["mol = gto.M(", '    atom="""']
    for s, x, y, z in atoms:
        lines.append(f"{s:<3}{x:13.6f}{y:13.6f}{z:13.6f}")
    lines += ['""",                      # 每一行: 元素 x y z  <--',
              '    unit="Angstrom",      # 座標單位: "Angstrom" 或 "Bohr"']
    lines += basis_lines(atoms, "    ")
    lines += [f"    charge={mol['charge']},             # 總電荷  <--",
              f"    spin={mol['spin']},               # {spin_note(mol)}  <--",
              "    symmetry=False,       # 要不要用分子對稱性",
              "    verbose=4,            # 輸出多詳細 (0 = 不印, 4 = 一般, 9 = 最多)",
              ")"]
    return "\n".join(lines) + "\n"


#掃描的第一段: 起始結構 + 改鍵長 / 鍵角的函數 + build_molecule
def picked_scan_molecule_part(opt):
    mol = opt["molecule"]
    atoms = mol["atoms"]
    used = used_scan_vars(opt)
    L = ["# 第一段  分子 (掃描的寫法請看 Molecule guide)"] + _source_lines(mol)
    L += ["", "#起始結構 (Å); 原子的編號: 畫面上 O1, H2 ... 從 1 開始, 程式裡的索引從 0 開始",
          "BASE = ["]
    for i, (s, x, y, z) in enumerate(atoms):
        L.append(f"    (\"{s}\", ({x:12.6f}, {y:12.6f}, {z:12.6f})),   # {i}: {molecule_library.label(atoms, i)}")
    L += ["]", "",
          "#掃描的變數: np.linspace(起點, 終點, 點數); 點數 = 1 就是固定不動  <--",
          "SCAN = {"]
    for row, name, start, end, points in used:
        coord = opt["scan_vars"][row][4]
        unit = "Å" if coord[0] == "bond" else "度"
        what = molecule_library.coordinate_name(atoms, coord)
        fixed = ", 固定" if points == 1 else ""
        L.append(f"    \"{name}\": np.linspace({num(start)}, {num(end)}, {points}),      # {what} ({unit}{fixed})")
    L += ["}", "", "",
          "#把原子 j 那一側的原子 (moving) 沿著 i -> j 的方向平移, 讓 i-j 的鍵長 = length (Å)",
          "def set_bond(xyz, i, j, length, moving):",
          "    d = xyz[j] - xyz[i]",
          "    r = np.linalg.norm(d)",
          "    xyz[moving] += (length - r) * d / r",
          "    return xyz",
          "",
          "",
          "#把原子 k 那一側的原子 (moving) 繞著原子 j 旋轉, 讓 i-j-k 的鍵角 = angle (度)",
          "def set_angle(xyz, i, j, k, angle, moving):",
          "    a, b = xyz[i] - xyz[j], xyz[k] - xyz[j]",
          "    axis = np.cross(a, b)                       # 旋轉軸: 垂直 i-j-k 這個平面",
          "    if np.linalg.norm(axis) < 1e-8:             # 三個原子在一直線上: 找一個垂直的軸",
          "        axis = np.cross(a, [1.0, 0.0, 0.0])",
          "        if np.linalg.norm(axis) < 1e-8:",
          "            axis = np.cross(a, [0.0, 1.0, 0.0])",
          "    axis = axis / np.linalg.norm(axis)",
          "    now = np.degrees(np.arccos(np.clip(a @ b / np.linalg.norm(a) / np.linalg.norm(b), -1.0, 1.0)))",
          "    t = np.radians(angle - now)",
          "    K = np.array([[0.0, -axis[2], axis[1]], [axis[2], 0.0, -axis[0]], [-axis[1], axis[0], 0.0]])",
          "    R = np.eye(3) + np.sin(t) * K + (1 - np.cos(t)) * K @ K      # 旋轉矩陣 (Rodrigues 公式)",
          "    xyz[moving] = (xyz[moving] - xyz[j]) @ R.T + xyz[j]",
          "    return xyz",
          "",
          "",
          "#給一組變數的值, 建立這個結構的分子 (照順序: 先改鍵長, 再改鍵角)",
          f"def build_molecule({', '.join(name for _, name, *_ in used)}):",
          "    xyz = np.array([p for _, p in BASE])"]
    ordered = sorted(used, key=lambda u: opt["scan_vars"][u[0]][4][0] != "bond")
    for row, name, *_ in ordered:
        coord = opt["scan_vars"][row][4]
        what = molecule_library.coordinate_name(atoms, coord)
        if coord[0] == "bond":
            i, j = coord[1:]
            moving = molecule_library.moving_atoms(atoms, i, j)
            L.append(f"    xyz = set_bond(xyz, {i}, {j}, {name}, {moving})      # {what}")
        else:
            i, j, k = coord[1:]
            moving = molecule_library.moving_atoms(atoms, j, k)
            L.append(f"    xyz = set_angle(xyz, {i}, {j}, {k}, {name}, {moving})      # {what}")
    L += ["    return gto.M(",
          "        atom=[(s, tuple(p)) for (s, _), p in zip(BASE, xyz)],",
          "        unit=\"Angstrom\",      # 座標單位: \"Angstrom\" 或 \"Bohr\""]
    L += basis_lines(atoms, "        ")
    L += [f"        charge={mol['charge']},             # 總電荷  <--",
          f"        spin={mol['spin']},               # {spin_note(mol)}  <--",
          "        symmetry=False,       # 掃描時建議 False (結構一變, 對稱性也會變)",
          "        verbose=0,            # 掃描時建議 0, 不然每一點都會印一大段",
          "    )"]
    return "\n".join(L) + "\n"
