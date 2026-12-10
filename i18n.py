##########
# 介面的語言 (英文 / 中文)
#
# 用法:
#   from i18n import tr
#   tr("Run")                          -> "Run" 或 "執行"
#   tr("Point {n} / {total}", n=3, total=9)
#   set_language("zh") / set_language("en")
#
# 程式裡的文字都用英文寫, 中文的翻譯放在 ZH (英文 -> 中文);
# ZH 裡找不到的文字, 中文模式也顯示英文 (不會出錯)
#
# 程式分成兩段:
#   第一段  切換語言
#   第二段  中文翻譯
##########
import sys


##############################################################################
# 第一段  切換語言
##############################################################################

LANGUAGES = {"en": "English", "zh": "中文"}
_current = "en"


def set_language(code):
    global _current
    _current = code if code in LANGUAGES else "en"


def language():
    return _current


#翻譯; 有 {名稱} 的話用 kwargs 填進去
def tr(text, **kwargs):
    if _current == "zh":
        text = ZH.get(text, text)
    return text.format(**kwargs) if kwargs else text


#Windows 的顯示語言是中文 -> "zh", 其他 -> "en"
def system_language():
    if sys.platform == "win32":
        try:
            import ctypes
            lang_id = ctypes.windll.kernel32.GetUserDefaultUILanguage()
            return "zh" if lang_id & 0x3FF == 0x04 else "en"      # 0x04 = 中文 (繁體、簡體)
        except (AttributeError, OSError):
            pass
    import locale
    name = (locale.getlocale()[0] or "").lower()
    return "zh" if name.startswith("zh") or "chinese" in name else "en"


##############################################################################
# 第二段  中文翻譯 (英文 -> 中文)
##############################################################################

ZH = {
    # ---------- 主視窗 ----------
    "Input file:": "輸入檔：",
    "(no file)": "(沒有檔案)",
    "(new file, not saved yet)": "(新檔案，還沒存檔)",
    "New file": "新檔案",
    "Molecule guide": "分子教材",
    "Browse...": "瀏覽...",
    "Save": "存檔",
    "Save as...": "另存新檔...",
    "Output folder:": "輸出資料夾：",
    "Same as input file": "和輸入檔相同",
    "Custom:": "自訂：",
    "Run": "執行",
    "Stop": "停止",
    "Check input": "檢查輸入檔",
    "Open output folder": "打開輸出資料夾",
    "Save output as...": "另存輸出...",
    "Clear output": "清除輸出",
    "App guide": "使用指南",
    "Language:": "語言：",
    "Input": "輸入",
    "Output": "輸出",
    "Line": "行",
    "Check result": "檢查結果",
    "Click New file to start a new input, or drag an input file (.inp) into this window.":
        "按「新檔案」開始寫一個新的輸入檔，或把輸入檔 (.inp) 拖進這個視窗。",
    "Click New file to start a new input, or Browse... to open one.":
        "按「新檔案」開始寫一個新的輸入檔，或按「瀏覽...」打開一個。",
    "Looking for Python with PySCF ...": "正在尋找裝有 PySCF 的 Python ...",
    "Ready.  PySCF {version}  ({python})": "準備好了。 PySCF {version}  ({python})",
    "No Python with PySCF found.": "找不到裝有 PySCF 的 Python。",
    "No Python with PySCF found.\nInstall it with:  pip install pyscf":
        "找不到裝有 PySCF 的 Python。\n請用這個指令安裝：  pip install pyscf",
    "Untitled": "未命名",
    "Save changes to the current input file?": "要儲存目前輸入檔的修改嗎？",
    "Cannot read {path}": "無法讀取 {path}",
    "Choose a PySCF input file": "選擇 PySCF 輸入檔",
    "PySCF input": "PySCF 輸入檔",
    "Python script": "Python 程式",
    "All files": "所有檔案",
    "Cannot save:\n{error}": "無法存檔：\n{error}",
    "Saved {path}": "已存檔 {path}",
    "Save input file": "儲存輸入檔",
    "Checking input ...": "正在檢查輸入檔 ...",
    "Check passed: no errors.": "檢查通過：沒有錯誤。",
    "Check: {errors} error(s), {warnings} warning(s).": "檢查結果：{errors} 個錯誤，{warnings} 個警告。",
    "  (first scan point)": "  (掃描的第一個點)",
    "  (last valid structure)": "  (上一個正確的結構)",
    "Fix the errors to see the structure": "修正錯誤後才會顯示結構",
    "Choose output folder": "選擇輸出資料夾",
    "Open or write an input file first.": "請先打開或寫一個輸入檔。",
    "Choose an output folder first.": "請先選擇輸出資料夾。",
    "The input check found errors.\nRun anyway?": "檢查發現錯誤。\n還是要執行嗎？",
    "Cannot create output folder:\n{error}": "無法建立輸出資料夾：\n{error}",
    "Cannot start: {error}": "無法開始：{error}",
    "Starting ...": "開始計算 ...",
    "Running {name} ...  elapsed {time}  |  estimated finish: estimating ...":
        "正在計算 {name} ...  已花 {time}  |  預估完成時間：估計中 ...",
    "Running {name} ...  elapsed {time}  |  estimated finish {clock} (about {left} left)":
        "正在計算 {name} ...  已花 {time}  |  預估 {clock} 完成（大約還要 {left}）",
    "Optimization: starting": "結構最佳化：開始",
    "Optimization step {n}": "結構最佳化第 {n} 步",
    "Stopped by user after {time}.": "已在 {time} 後手動停止。",
    "Finished in {time}.": "完成，共花 {time}。",
    "Failed (exit code {code}) after {time}.": "失敗 (結束代碼 {code})，花了 {time}。",
    "{message}  Output: {path}": "{message}  輸出檔：{path}",
    "Done": "完成",
    "Stopped": "已停止",
    "Failed": "失敗",
    "Point {n} / {total}": "第 {n} / {total} 點",
    "Save output": "儲存輸出",
    "A calculation is running. Stop it and quit?": "計算還在進行中。要停止並關閉嗎？",

    # ---------- New file 視窗 ----------
    "New input file": "新的輸入檔",
    " 1. Molecule ": " 1. 分子 ",
    "Scan": "掃描",
    "Single structure": "單一結構",
    "Paste coordinates ...": "貼上座標 ...",
    "Periodic table ...": "週期表 ...",
    "Back to the water example": "回到水分子範例",
    "Bond / angle": "鍵長 / 鍵角",
    "Scan variable": "掃描變數",
    "Start": "起點",
    "End": "終點",
    "Points": "點數",
    "(not used)": "(不用)",
    "O-H bond 1": "O-H 鍵長 1",
    "O-H bond 2": "O-H 鍵長 2",
    "H-O-H angle": "H-O-H 鍵角",
    "Write the molecule yourself in the editor (a water molecule is put in as an example).":
        "分子請自己在編輯區寫 (先放了一個水分子當範例)。",
    "The coordinates of the chosen molecule are put in the editor.": "選的分子的座標會放進編輯區。",
    "Molecule: {title},  {n} electrons, spin {spin}   [{source}]": "分子：{title}，{n} 個電子，spin {spin}   [{source}]",
    "Molecule: water example (edit it yourself in the editor)": "分子：水分子範例 (自己在編輯區修改)",
    "Choose a bond length or angle for each row; Points = 1 means fixed at Start.\n"
    "Atoms are numbered from 1 (O1, H2, ...), the same as in the generated input.":
        "每一列選一個鍵長或鍵角；點數 = 1 表示固定在起點。\n"
        "原子從 1 開始編號 (O1、H2、...)，和產生的輸入檔一樣。",
    "Points = 1 means fixed at Start.  Example: water, row 1/2 = O-H bond lengths (Å), "
    "row 3 = H-O-H angle (degree).\nThe molecule itself (build_molecule) is written in the editor.":
        "點數 = 1 表示固定在起點。範例是水分子：第 1、2 列 = O-H 鍵長 (Å)，"
        "第 3 列 = H-O-H 鍵角 (度)。\n分子本身 (build_molecule) 寫在編輯區。",
    " 2. Method ": " 2. 計算方法 ",
    "Reference:": "參考態：",
    "Restricted (closed shell)": "限制 (閉殼層)",
    "Unrestricted (open shell)": "非限制 (開殼層)",
    "Restricted open shell": "限制開殼層",
    "DFT functional:": "DFT 泛函：",
    "CASSCF active orbitals:": "CASSCF 活性軌域數：",
    "active electrons:": "活性電子數：",
    " 3. Results ": " 3. 結果 ",
    "Energy also in eV": "能量也用 eV",
    "Energy also in kcal/mol": "能量也用 kcal/mol",
    "Energy also in cm⁻¹": "能量也用 cm⁻¹",
    "Orbital energies + HOMO / LUMO": "軌域能量 + HOMO / LUMO",
    "Mulliken charges": "Mulliken 電荷",
    "Dipole moment": "偶極矩",
    "CASSCF natural occupations": "CASSCF 自然軌域佔據數",
    "Energy  →  <input name>_energy.txt": "能量  →  <輸入檔名>_energy.txt",
    "Geometry  →  <input name>.xyz": "結構  →  <輸入檔名>.xyz",
    "Orbitals  →  <input name>.molden  (view in Jmol / Avogadro)":
        "軌域  →  <輸入檔名>.molden  (用 Jmol / Avogadro 看)",
    "Checkpoint  →  <input name>.chk  (restart later)": "Checkpoint  →  <輸入檔名>.chk  (之後可以接著算)",
    "Geometry  →  <input name>_scan.xyz  (all scan structures, always saved)": "結構  →  <輸入檔名>_scan.xyz  (所有掃描的結構，掃描時一定存)",
    "Total: {n} points": "共 {n} 個點",
    "Columns in the scan table (the energy in Hartree is always included):":
        "掃描表格的欄位 (一定會有 Hartree 的能量)：",
    "Save to the output folder (the scan table <input name>_scan.csv is always saved):":
        "存到輸出資料夾 (一定會存掃描表格 <輸入檔名>_scan.csv)：",
    "Print (the total energy in Hartree is always printed):": "印出 (一定會印 Hartree 的總能量)：",
    "Save to the output folder:": "存到輸出資料夾：",
    "Cancel": "取消",
    "Create": "建立",

    # ---------- 選項檢查 (input_builder) ----------
    "{method} needs a Restricted or Unrestricted reference.": "{method} 需要「限制」或「非限制」參考態。",
    "CASSCF needs a Restricted or Restricted open shell reference.": "CASSCF 需要「限制」或「限制開殼層」參考態。",
    "Choose a DFT functional.": "請選一個 DFT 泛函。",
    "CASSCF needs at least 1 active orbital and 1 active electron.": "CASSCF 至少要 1 個活性軌域和 1 個活性電子。",
    "Geometry optimization cannot use CCSD(T); optimize with CCSD instead.": "結構最佳化不能用 CCSD(T)，請改用 CCSD 最佳化。",
    "Optimize the geometry first (energy minimization, needs geomeTRIC)": "先做結構最佳化 (energy minimization，需要 geomeTRIC)",
    "(geometry optimization needs it: pip install geometric)": "(結構最佳化需要它，請執行 pip install geometric)",
    "{name}: charge {charge} leaves no electrons.": "{name}：電荷 {charge} 會讓分子沒有電子。",
    "{name}: {n} electrons cannot have spin = {spin} (use {a}, {b}, ...).":
        "{name}：{n} 個電子不能是 spin = {spin} (請用 {a}、{b}、...)。",
    "CASSCF: {nelecas} active electrons, but the molecule has only {n}.":
        "CASSCF：活性電子 {nelecas} 個，但分子只有 {n} 個電子。",
    "CASSCF: {ncas} active orbitals hold at most {max} electrons.": "CASSCF：{ncas} 個活性軌域最多只能放 {max} 個電子。",
    "CASSCF: with spin = {spin}, the number of active electrons must be odd.": "CASSCF：spin = {spin} 時，活性電子數要是奇數。",
    "CASSCF: with spin = {spin}, the number of active electrons must be even.": "CASSCF：spin = {spin} 時，活性電子數要是偶數。",
    "'{name}' cannot be a variable name (use letters, digits, _).": "「{name}」不能當變數名稱 (請用英文字母、數字、_)。",
    "Variable name '{name}' is used twice.": "變數名稱「{name}」用了兩次。",
    "{name}: points must be a whole number >= 1.": "{name}：點數要是 1 以上的整數。",
    "{name}: start and end must be numbers.": "{name}：起點和終點要是數字。",
    "{name}: choose which bond or angle it is.": "{name}：請選是哪一個鍵長或鍵角。",
    "{name}: a bond length must be > 0.": "{name}：鍵長要大於 0。",
    "{name}: an angle must be between 0 and 180 degrees.": "{name}：鍵角要在 0 到 180 度之間。",
    "Give at least one scan variable a name.": "至少要幫一個掃描變數取名字。",
    "At least one variable needs more than 1 point.": "至少要有一個變數的點數大於 1。",

    # ---------- 3D 預覽 ----------
    "3D preview": "3D 預覽",
    "Reset view": "重設視角",
    "Labels": "標籤",
    "Drag to rotate": "拖曳可以旋轉",
    "No structure yet": "還沒有結構",
    "No molecule": "沒有分子",

    # ---------- 週期表視窗 ----------
    "Pick a molecule": "選擇分子",
    "Click an element to add one atom, right-click to remove one.  "
    "Molecules made of the chosen elements are listed below.":
        "按元素加一個原子，按右鍵減一個。下面會列出用這些元素組成的分子。",
    "Clear": "清除",
    "Molecule": "分子",
    "Formula": "化學式",
    "Charge": "電荷",
    "Spin": "Spin",
    "Geometry from": "座標來源",
    "Search PubChem (internet)": "查詢 PubChem (要網路)",
    "{formula}    ({n} electrons when neutral)": "{formula}    (中性時 {n} 個電子)",
    "Nothing chosen yet (all built-in molecules are listed)": "還沒有選元素 (列出全部內建分子)",
    "Not in the built-in list. Try Search PubChem.": "內建的分子裡沒有，試試查詢 PubChem。",
    "Downloading the 3D structure from PubChem ...": "正在從 PubChem 下載 3D 結構 ...",
    "PubChem download failed": "PubChem 下載失敗",
    "PubChem has no 3D structure for this compound (often a salt or a mixture).":
        "PubChem 沒有這個化合物的 3D 結構 (通常是鹽類或混合物)。",
    "Searching PubChem for {formula} ...": "正在查詢 PubChem：{formula} ...",
    "PubChem: {n} found": "PubChem：找到 {n} 個",
    "PubChem has nothing with the formula {formula}.": "PubChem 沒有化學式是 {formula} 的分子。",
    "PubChem search failed (check the internet)": "PubChem 查詢失敗 (請檢查網路)",
    "Charge:": "電荷：",
    "Spin (2S):": "Spin (2S)：",
    "Charge and spin must be whole numbers.": "電荷和 spin 要是整數。",
    "{n} electrons cannot have spin = {spin}. Use {a}, {b}, ...": "{n} 個電子不能是 spin = {spin}。請用 {a}、{b}、...",
    "singlet": "單重態", "doublet": "雙重態", "triplet": "三重態", "quartet": "四重態",
    "quintet": "五重態", "sextet": "六重態", "septet": "七重態",
    "{n} electrons, spin = {spin} ({state}, {spin} unpaired).": "{n} 個電子，spin = {spin} ({state}，{spin} 個未成對電子)。",
    "  Open shell: the reference will be set to Unrestricted.": "  開殼層：參考態會改成「非限制」。",
    "\nSpin is guessed from the number of electrons (lowest possible). Check it if unsure.":
        "\nspin 是依電子數判斷的 (最低的可能)，不確定的話請確認。",
    "Use this molecule": "使用這個分子",
    "Built-in: experimental geometry": "內建：實驗結構",
    "Built-in: typical bond lengths (optimize first)": "內建：一般的鍵長 (請先最佳化)",
    "Single atom (ground-state spin)": "單一原子 (基態的 spin)",
    "PubChem CID {cid} (3D conformer, optimize first)": "PubChem CID {cid} (3D 結構，請先最佳化)",

    # ---------- 貼上座標的視窗 ----------
    "Paste coordinates": "貼上座標",
    "Paste the coordinates of one molecule here (Ctrl+V), for example copied from Avogadro.\n"
    "  Cartesian:  one atom per line, element x y z   (xyz files, GAMESS, MOPAC, Turbomole also work)\n"
    "  Z-matrix:   O  /  H 1 0.96  /  H 1 0.96 2 104.5  /  ...   (variables such as  R1 = 0.96  may follow the atoms)":
        "把一個分子的座標貼在這裡 (Ctrl+V)，例如從 Avogadro 複製的。\n"
        "  直角座標：每一行一個原子，元素 x y z   (xyz 檔、GAMESS、MOPAC、Turbomole 也可以)\n"
        "  Z-matrix：O  /  H 1 0.96  /  H 1 0.96 2 104.5  /  ...   (變數例如  R1 = 0.96  可以寫在原子後面)",
    "Paste from clipboard": "從剪貼簿貼上",
    "   Unit:": "   單位：",
    "Name:": "名稱：",
    "(empty = the formula)": "(空白 = 化學式)",
    "Paste coordinates on the left": "請在左邊貼上座標",
    "Cannot read the coordinates": "看不懂這些座標",
    "Read as {kind}: {n} atoms, {formula}.": "讀成 {kind}：{n} 個原子，{formula}。",
    "Cartesian": "直角座標",
    "Z-matrix": "Z-matrix",
    "Pasted {kind} coordinates": "貼上的 {kind}",

    # ---------- 讀座標的錯誤 (molecule_library) ----------
    "Nothing to read yet.": "還沒有內容。",
    "Turbomole $coord block: read as Bohr.": "Turbomole 的 $coord 區塊：當成 Bohr 讀。",
    "Bond lengths read as Bohr.": "鍵長當成 Bohr 讀。",
    "Two atoms are only {d} Å apart. Wrong unit?": "有兩個原子只距離 {d} Å，單位是不是選錯了？",
    "Line {n}: cannot read '{token}' in '{line}'.": "第 {n} 行：看不懂「{line}」裡的「{token}」。",
    "Line {n}: no element in '{line}'.": "第 {n} 行：「{line}」裡沒有元素。",
    "Line {n}: expected 'element x y z', got '{line}'.": "第 {n} 行：應該是「元素 x y z」，但讀到「{line}」。",
    "No atoms found.": "沒有找到原子。",
    "Line {n}: unknown atom '{token}'.": "第 {n} 行：不知道原子「{token}」是哪一個。",
    "Line {n}: atom {token} must be defined on an earlier line.": "第 {n} 行：原子 {token} 要在前面的行先定義。",
    "Line {n}: variable '{name}' has no value.": "第 {n} 行：變數「{name}」沒有給值。",
    "Line {n}: atom {here} needs {count} values after the element, got '{line}'.":
        "第 {n} 行：第 {here} 個原子在元素後面要有 {count} 個值，但讀到「{line}」。",

    # ---------- 檢查輸入檔 (check_input) ----------
    "Syntax error: {msg}": "語法錯誤：{msg}",
    "pyflakes not installed, name check skipped (pip install pyflakes)":
        "沒有安裝 pyflakes，跳過名稱檢查 (pip install pyflakes)",
    "No molecule was built (no gto.M(...) or mol.build() reached).":
        "沒有建立分子 (沒有執行到 gto.M(...) 或 mol.build())。",
    "Molecule OK: {formula}, {nelectron} electrons, charge {charge}, spin {spin}, basis {basis}, {nao} basis functions":
        "分子正確：{formula}，{nelectron} 個電子，電荷 {charge}，spin {spin}，基底 {basis}，{nao} 個基底函數",
    "undefined name {name}": "沒有定義的名稱 {name}",
    "{name} imported but unused": "import 了 {name} 但沒有用到",
    "local variable {name} is assigned to but never used": "區域變數 {name} 有設定但沒有用到",
    "redefinition of unused {name} from line {line}": "第 {line} 行的 {name} 還沒用到就被重新定義",

    #結果圖 (result_viewer.py)
    "Results plot": "結果圖",
    "Press Results plot to see the energy curve and the structures.": "按「結果圖」看能量曲線和對應的結構。",
    "Results: {name}": "結果圖：{name}",
    "geometry optimization": "結構最佳化",
    "scan": "掃描",
    "No results to plot yet.\nRun a scan or a geometry optimization first (results are read from {folder}).":
        "還沒有結果可以畫。\n請先做掃描或結構最佳化 (結果從 {folder} 讀)。",
    "{file} is not a scan table made by this app.": "{file} 不是這個 App 產生的掃描表格。",
    "Energy:": "能量：",
    "Click a point to see its structure.": "點圖上的點，可以看那一點的結構。",
    "Play": "播放",
    "Pause": "暫停",
    "Loop": "重複播放",
    "Slow": "慢",
    "Normal": "一般",
    "Fast": "快",
    "Save plot (PNG)...": "存能量圖 (PNG)...",
    "Save animation (GIF)...": "存動畫 (GIF)...",
    "Save plot": "存能量圖",
    "Save animation": "存動畫",
    "Geometry optimization: {n} steps": "結構最佳化：共 {n} 步",
    ",  energy dropped by {de:.4f} kcal/mol": "，能量下降 {de:.4f} kcal/mol",
    "Scan of {names}: {n} points": "掃描 {names}：共 {n} 個點",
    ",  {bad} not converged (×)": "，{bad} 個點沒收斂 (×)",
    ",  some structures missing (old scan without {file})": "，有些點沒有結構 (舊的掃描，沒有存 {file})",
    "Optimization step": "最佳化的步數",
    "Scan point": "掃描的點",
    "No points yet": "還沒有點",
    "Step {i} / {n}": "第 {i} / {n} 步",
    "Point {i} / {n}": "第 {i} / {n} 點",
    "No structure saved for this point": "這一點沒有存結構",
    "NOT converged": "沒收斂",
    "No structures to animate.": "沒有結構可以做動畫。",
}
