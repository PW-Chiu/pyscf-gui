# PySCF GUI

[English](README.en.md) | 中文

**非官方**的 [PySCF](https://github.com/pyscf/pyscf) Windows 桌面圖形介面。用勾選和週期表寫出 PySCF 輸入檔，自動檢查錯誤、看 3D 結構，按 Run 就開始計算。

> 這個專案和 PySCF 官方團隊沒有關係，也沒有得到官方背書。它只是呼叫你電腦上已經安裝的 PySCF。

![主畫面](docs/images/main_window.png)

## 功能

- **丟檔案就能算**：把 `.inp` 輸入檔（內容就是 PySCF 的 Python 程式）拖進視窗，按 **Run**。輸出會即時顯示，也會存成 `.out` 檔，可以選放在輸入檔的資料夾或自己指定的資料夾。
- **用勾選寫輸入檔**（New file）：
  - 方法：HF、DFT、MP2、CCSD、CCSD(T)、CASSCF；參考態 R / U / RO
  - 要印出或存下的結果：eV / kcal/mol / cm⁻¹、軌域能量、Mulliken 電荷、偶極矩、CASSCF 自然軌域佔據數、xyz / molden / chk
  - **單一結構** 或 **掃描**（最多 3 個變數，結果一點一行存成 csv，可以另存所有結構的 xyz）
  - **結構最佳化**（energy minimization）：單一結構時勾一下，就用選的方法（HF、DFT、MP2、CCSD、CASSCF）先找能量最低的結構，再算結果；用 [geomeTRIC](https://github.com/leeping/geomeTRIC)
- **週期表選分子**：點元素，列出可能的分子（內建 42 個常用分子，或上網查 PubChem），自動填好座標、電荷和 spin。
- **貼上座標**：從 Avogadro 等程式複製座標貼上，直角座標和 Z-matrix 都可以。
- **掃描鍵長 / 鍵角**：選了分子之後，直接從選單選要掃描哪根鍵或哪個鍵角。
- **自動檢查**：打字停下來就檢查語法、沒定義的變數，並實際建一次分子（電子數和 spin 對不對、基底有沒有），錯誤會標出是第幾行。
- **3D 預覽**：黑底的球棍模型，滑鼠拖曳旋轉。
- **進度條**：0 ~ 100%，左下顯示已花的時間和預估幾點完成。掃描照點數算；單點計算和結構最佳化從每一圈的收斂量估計。
- **結果圖**：掃描的能量曲線（2 個變數時是位能面的等高線圖）、結構最佳化每一步的能量；點曲線上的點就看到那一點的結構，可以播放動畫（最佳化從起始結構一步一步變到最後），存成 PNG / GIF。計算還在跑時也會自動更新。
- **中英文介面**：按鈕列的「語言」選單可以隨時切換 English / 中文，會記住上次的選擇；第一次開啟時依 Windows 的語言決定。
- **使用指南**（F1）和**分子教材**，中英文各一份。New file 產生的輸入檔，註解是中文。

| New file | 週期表 | 貼上座標 |
|---|---|---|
| ![New file](docs/images/new_file.png) | ![週期表](docs/images/periodic_table.png) | ![貼上座標](docs/images/paste_coordinates.png) |

## 安裝

需要 Windows 和 Python 3.10 以上。開發和測試環境是 Windows 10、Python 3.10、PySCF 2.15.1。

```powershell
git clone https://github.com/PW-Chiu/pyscf-gui.git
cd pyscf-gui
python -m venv venv
venv\Scripts\activate
pip install -r requirements.txt
```

## 執行

```powershell
venv\Scripts\python.exe pyscf_gui.py
```

想做桌面捷徑的話，目標設成 `venv\Scripts\pythonw.exe pyscf_gui.py`（用 `pythonw.exe` 就不會多一個黑色視窗）。

執行計算用的 Python 會自動找：`pyscf_gui.py` 旁邊的 `venv`、開介面的 Python、PATH 上的 Python，第一個裝了 PySCF 的就用它。

## 怎麼用

1. 按 **New file**，選分子（週期表、貼上座標，或用水分子範例自己改）、計算方法和要的結果，按 **Create**。
2. 看左下的檢查結果和右邊的 3D 預覽。
3. 選輸出資料夾，按 **Run**。

詳細的說明在 App 裡按 **使用指南 / App guide**（或 F1），分子和掃描的寫法按 **分子教材 / Molecule guide**。

## 檔案

| 檔案 | 內容 |
|---|---|
| `pyscf_gui.py` | 主程式（視窗、執行計算、New file 視窗） |
| `input_builder.py` | 依照勾選寫出輸入檔 |
| `check_input.py` | 檢查輸入檔（語法、pyflakes、實際建一次分子） |
| `molecule_view.py` | 3D 分子預覽 |
| `molecule_library.py` | 元素、內建分子庫、PubChem 查詢、讀貼上的座標 |
| `molecule_picker.py` | 週期表視窗、貼上座標的視窗 |
| `result_viewer.py` | 結果圖：能量曲線、位能面、結構動畫 |
| `progress.py` | 估計計算進度和預估完成時間 |
| `i18n.py` | 介面的語言切換和中文翻譯 |
| `app_guide.txt` / `app_guide.en.txt` | 使用指南（中文 / 英文） |
| `molecule_guide.txt` / `molecule_guide.en.txt` | 分子和掃描的寫法（中文 / 英文） |
| `examples/` | 範例輸入檔（`h2o_error.inp` 是故意寫錯的，用來看檢查的效果） |

## 引用 PySCF

用這個介面算的結果，計算本身是 PySCF 做的。發表時請引用 PySCF：

- Q. Sun *et al.*, "Recent developments in the PySCF program package", *J. Chem. Phys.* **153**, 024109 (2020).
- Q. Sun *et al.*, "PySCF: the Python-based simulations of chemistry framework", *WIREs Comput. Mol. Sci.* **8**, e1340 (2018).

有用結構最佳化的話，也請引用 geomeTRIC：

- L.-P. Wang and C. Song, "Geometry optimization made simple with translation and rotation coordinates", *J. Chem. Phys.* **144**, 214108 (2016).

PubChem 的結構資料來自 [PubChem](https://pubchem.ncbi.nlm.nih.gov/)（美國 NCBI）。

## 授權

[MIT License](LICENSE)。PySCF 本身是 Apache License 2.0，這個專案沒有包含 PySCF 的程式碼。
