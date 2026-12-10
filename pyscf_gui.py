##########
# PySCF 圖形介面 (非官方): 丟入 .inp 輸入檔, 預覽 + 自動檢查, 按 Run 就計算, 輸出檔放到指定的資料夾
#
# 用法:
#   1. python pyscf_gui.py (或做一個桌面捷徑: pythonw.exe pyscf_gui.py)
#   2. 把 PySCF 的輸入檔 (.inp, 內容是 PySCF 的 Python 程式; .py 也可以) 拖進視窗,
#      或按 "Browse..." 選檔案;
#      或按 "New file" 開一個新的輸入檔: 計算方法和要印/存的結果用勾選的,
#      分子用週期表選 (Periodic table ...)、貼上座標 (Paste coordinates ...),
#      或自己照 "Molecule guide" 的教材寫
#   3. Input 分頁可以直接編輯輸入檔 (Ctrl+S 存檔); 打字停下來 1 秒多會自動檢查,
#      結果列在下面, 點一下錯誤訊息會跳到那一行;
#      右邊是 3D 分子預覽 (檢查時建好的分子, 掃描時是第一個點), 滑鼠拖曳可以旋轉
#   4. 選輸出資料夾: 和輸入檔同一個資料夾, 或自己指定一個資料夾
#   5. 按 "Run" 開始計算 (有改過會先存檔); 輸出會即時顯示在 Output 分頁,
#      下面左邊是已經花的時間和預估完成的時間, 右邊是進度條 (0 ~ 100%); 計算中可以按 "Stop" 中斷
#   不知道怎麼用的話: 按 "App guide" (或 F1) 打開使用指南 (app_guide.txt)
#
# 執行計算的 Python 會自動找 (要有 pyscf), 不用自己選
#
# 輸出:
#   輸出資料夾/輸入檔名.out   畫面上顯示的全部輸出 (邊算邊寫, 中斷也會留下已經算的部分)
#   輸入檔自己寫出的檔案      計算時的工作資料夾 = 輸出資料夾, 所以也會放在那裡
#   (輸入檔裡要讀別的檔案時, 請用完整路徑, 因為工作資料夾不一定是輸入檔的資料夾)
#
# 輸出資料夾的設定會記在 pyscf_gui_config.json, 下次開啟時沿用
#
# 程式分成八段:
#   第一段  工具函數 (自動找 Python, 讀寫設定檔)
#   第二段  背景工作 (計算的子程序, 檢查輸入檔的子程序)
#   第三段  視窗的版面
#   第四段  開檔 / 新檔 / 存檔 / 拖放 / 編輯器 / 檢查
#   第五段  輸出資料夾
#   第六段  執行 / 中斷 / 存檔
#   第七段  New file 的勾選視窗
#   第八段  主程式 + 參數
#
# 需要: tkinter (Python 內建), tkinterdnd2 (拖放檔案), pyflakes (檢查沒定義的名稱), matplotlib (3D 預覽);
#       執行計算的 Python 要有 pyscf (pip install -r requirements.txt)
##########
import json
import os
import queue
import shutil
import subprocess
import sys
import tempfile
import threading
import time
import tkinter as tk
from pathlib import Path
from tkinter import filedialog, messagebox, ttk

import i18n                                # 介面的語言 (英文 / 中文)
from i18n import tr
import input_builder                       # 依照勾選寫出輸入檔 (同一個資料夾的 input_builder.py)
from molecule_view import MoleculeView     # 3D 分子預覽 (同一個資料夾的 molecule_view.py)
import molecule_library                    # 元素、內建分子庫、鍵長 / 鍵角 (molecule_library.py)
from molecule_picker import MoleculePicker, PasteCoordinates, source_text  # 週期表選分子 / 貼上座標 (molecule_picker.py)
from result_viewer import has_results, open_results    # 結果圖: 能量曲線 + 結構動畫 (result_viewer.py)
from progress import ProgressEstimator     # 進度和剩下時間的估計 (progress.py)

#拖放檔案的套件; 沒有安裝的話介面照樣能用, 只是不能拖放
try:
    from tkinterdnd2 import DND_FILES, TkinterDnD
except ImportError:
    TkinterDnD = None

HERE = Path(__file__).resolve().parent
CONFIG_FILE = HERE / "pyscf_gui_config.json"
CHECK_SCRIPT = HERE / "check_input.py"
#教材和指南: 中文 xxx.txt, 英文 xxx.en.txt
GUIDE_FILES = {"zh": HERE / "molecule_guide.txt", "en": HERE / "molecule_guide.en.txt"}       # 分子怎麼寫的教材
APP_GUIDE_FILES = {"zh": HERE / "app_guide.txt", "en": HERE / "app_guide.en.txt"}             # App 的使用指南
NO_WINDOW = getattr(subprocess, "CREATE_NO_WINDOW", 0)       # 子程序不要跳出黑色視窗


##############################################################################
# 第一段  工具函數
##############################################################################

#子程序共用的環境變數
def child_env():
    env = os.environ.copy()
    env["PYTHONUNBUFFERED"] = "1"         # 輸出不要累積, 一印就送出來
    env["PYTHONIOENCODING"] = "utf-8"     # 中文輸出不會變成亂碼或出錯
    env["PYTHONUTF8"] = "1"               # 讀檔預設用 UTF-8 (PySCF verbose>=4 會讀輸入檔本身, 中文註解在 cp950 下會出錯)
    env["PYSCF_GUI_LANG"] = i18n.language()   # 檢查輸入檔的訊息用同樣的語言
    return env


#檢查某個 Python 有沒有 pyscf, 回傳版本字串; 沒有的話回傳 None
def pyscf_version(python):
    try:
        result = subprocess.run(
            [python, "-c", "import pyscf; print(pyscf.__version__)"],
            capture_output=True, text=True, timeout=60, creationflags=NO_WINDOW)
    except (OSError, subprocess.TimeoutExpired):
        return None
    if result.returncode != 0:
        return None
    return result.stdout.strip()


#可能的 Python 位置, 照順序試
#參數指定的 > 這個檔案同一層或上一層的 venv > 開啟介面的這個 Python > PATH 上的 python
def python_candidates(setting_python):
    candidates = []
    if setting_python:
        candidates.append(setting_python)
    for folder in [HERE, HERE.parent]:
        candidates.append(str(folder / "venv" / "Scripts" / "python.exe"))
    exe = Path(sys.executable)
    if exe.name.lower() == "pythonw.exe":                 # 用 pythonw.exe 開介面時, 換成同一個資料夾的 python.exe
        exe = exe.parent / "python.exe"
    candidates.append(str(exe))
    try:
        found = subprocess.run(["where", "python"], capture_output=True, text=True,
                               timeout=10, creationflags=NO_WINDOW)
        candidates += found.stdout.split()
    except (OSError, subprocess.TimeoutExpired):
        pass
    unique = []
    for c in candidates:
        if c not in unique and Path(c).is_file():
            unique.append(c)
    return unique


#回傳第一個有 pyscf 的 (python 路徑, pyscf 版本); 都沒有的話回傳 (None, None)
def find_python(setting_python):
    for python in python_candidates(setting_python):
        version = pyscf_version(python)
        if version:
            return python, version
    return None, None


#把秒數寫成 1 h 02 m 03 s 這種格式
def format_seconds(seconds):
    seconds = int(seconds)
    h, rest = divmod(seconds, 3600)
    m, s = divmod(rest, 60)
    if h > 0:
        return f"{h} h {m:02d} m {s:02d} s"
    if m > 0:
        return f"{m} m {s:02d} s"
    return f"{s} s"



#彩色按鈕 (Run 綠色、Stop 紅色); 不能按的時候變灰色, 一眼看得出來現在能不能按
#ttk 的按鈕在 Windows 上不能改底色, 所以用 tk.Button
class ColorButton(tk.Button):
    GRAY = "#c8c8c8"

    def __init__(self, parent, color, pressed_color, **kwargs):
        self.color, self.pressed_color = color, pressed_color
        super().__init__(parent, fg="white", activeforeground="white", disabledforeground="#f4f4f4",
                         font=("Segoe UI", 10, "bold"), relief="flat", bd=0, padx=16, pady=2, **kwargs)
        self._paint()

    #換 state (可以按 / 不能按) 的時候順便換顏色
    def configure(self, cnf=None, **kwargs):
        result = super().configure(cnf, **kwargs)
        if "state" in kwargs:
            self._paint()
        return result

    config = configure

    def _paint(self):
        on = str(self.cget("state")) != "disabled"
        super().configure(bg=self.color if on else self.GRAY,
                          activebackground=self.pressed_color if on else self.GRAY,
                          cursor="hand2" if on else "arrow")

#現在的時間 + seconds -> 預估完成的時間: 今天就是 "14:05", 不是今天就加上日期 "12/11 09:30"
def finish_clock(seconds):
    now = time.time()
    end = time.localtime(now + seconds)
    if time.strftime("%Y%m%d", end) == time.strftime("%Y%m%d", time.localtime(now)):
        return time.strftime("%H:%M", end)
    return f"{end.tm_mon}/{end.tm_mday} " + time.strftime("%H:%M", end)


#讀設定檔; 沒有或壞掉的話回傳空的 dict
def load_config():
    try:
        return json.loads(CONFIG_FILE.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def save_config(config):
    try:
        CONFIG_FILE.write_text(json.dumps(config, indent=2, ensure_ascii=False), encoding="utf-8")
    except OSError:
        pass


##############################################################################
# 第二段  背景工作
##############################################################################

#一次計算 = 一個子程序
#讀輸出的工作放在另一個執行緒: 每一行同時寫進 .out 檔, 並放進 queue 給視窗顯示
#(tkinter 的元件只能在主執行緒裡改, 所以不能在讀輸出的執行緒裡直接寫進視窗)
class Calculation:

    def __init__(self, python, script, work_folder, out_file):
        self.python = python
        self.script = Path(script)
        self.work_folder = Path(work_folder)
        self.out_file = Path(out_file)
        self.lines = queue.Queue()
        self.process = None
        self.start_time = None
        self.stopped_by_user = False
        self.done = threading.Event()        # .out 檔寫完、子程序結束之後才設定

    def start(self, header):
        self.log = open(self.out_file, "w", encoding="utf-8")
        self.log.write(header)
        self.process = subprocess.Popen(
            [self.python, "-u", str(self.script)],
            cwd=str(self.work_folder),
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,           # 錯誤訊息也一起顯示
            env=child_env(),
            creationflags=NO_WINDOW,
        )
        self.start_time = time.time()
        threading.Thread(target=self._read_output, daemon=True).start()

    def _read_output(self):
        for raw in self.process.stdout:
            line = raw.decode("utf-8", errors="replace").replace("\r\n", "\n")
            self.log.write(line)
            self.log.flush()
            self.lines.put(line)
        self.process.wait()
        self.done.set()

    def is_running(self):
        return not self.done.is_set()

    def stop(self):
        if self.process is not None and self.process.poll() is None:
            self.stopped_by_user = True
            self.process.kill()

    #最後一行 (完成/失敗/中斷) 寫進 .out 再關檔
    def close(self, footer):
        self.log.write(footer)
        self.log.close()

    def elapsed(self):
        return time.time() - self.start_time


#在背景執行 check_input.py, 結果放在 self.results (list of dict)
#檢查的是編輯器裡現在的內容 (還沒存檔也可以): 先寫到暫存資料夾裡, 再檢查那個暫存檔
#工作資料夾也是這個暫存資料夾 (輸入檔一開始就開檔寫入的話, 例如掃描的 csv, 才不會留在你的資料夾), 檢查完整個刪掉
class InputCheck:

    def __init__(self, python, text, timeout):
        self.folder = Path(tempfile.mkdtemp(prefix="pyscf_gui_check_"))   # 每次檢查用不同的資料夾, 不會互相蓋掉
        self.copy = self.folder / "input_check.inp"
        self.copy.write_text(text, encoding="utf-8")
        self.python = python
        self.timeout = timeout
        self.results = None
        threading.Thread(target=self._run, daemon=True).start()

    def _run(self):
        try:
            done = subprocess.run(
                [self.python, str(CHECK_SCRIPT), str(self.copy)],
                cwd=str(self.folder), capture_output=True, timeout=self.timeout,
                env=child_env(), creationflags=NO_WINDOW)
            lines = done.stdout.decode("utf-8", errors="replace").strip().splitlines()
            self.results = json.loads(lines[-1])
        except subprocess.TimeoutExpired:
            self.results = [{"level": "warning", "line": None,
                             "message": f"Check stopped after {self.timeout} s (input runs too long before building the molecule)."}]
        except (OSError, ValueError, IndexError):
            self.results = [{"level": "warning", "line": None, "message": "Check could not run."}]
        finally:
            shutil.rmtree(self.folder, ignore_errors=True)

    def finished(self):
        return self.results is not None


##############################################################################
# 第三段  視窗的版面
##############################################################################

class PySCFGui:

    def __init__(self, root, settings):
        self.root = root
        self.settings = settings
        self.config = load_config()
        self.calculation = None
        self.check = None
        self.script_path = None
        self.python = None
        self.saved_text = ""                # 上次存檔 (或開檔) 時的內容, 用來判斷有沒有改過
        self._check_timer = None            # 打字停下來後自動檢查的計時器
        self._texts = []                    # (元件, 英文) 換語言時重設文字
        self._status = ("", {})             # 狀態列的 (英文, 參數), 換語言時重新翻譯
        self._progress_text = ("", {})      # 進度文字的 (英文, 參數)
        self._script_label = ("(no file)", {})   # 沒有檔名時輸入檔欄位的 (英文, 參數)

        #語言: 上次選的 (設定檔) > settings["language"] > Windows 的顯示語言
        i18n.set_language(self.config.get("language") or settings.get("language") or i18n.system_language())

        root.title("PySCF GUI")
        root.geometry(settings["window_size"])
        mono = ("Consolas", settings["font_size"])

        top = ttk.Frame(root, padding=8)
        top.pack(fill="x")
        top.columnconfigure(1, weight=1)

        #第一行: 輸入檔 + 新檔 / 開檔 / 存檔
        self._t(ttk.Label(top), "Input file:").grid(row=0, column=0, sticky="w")
        self.script_var = tk.StringVar(value=tr("(no file)"))
        ttk.Entry(top, textvariable=self.script_var, state="readonly").grid(
            row=0, column=1, sticky="ew", padx=4)
        file_buttons = ttk.Frame(top)
        file_buttons.grid(row=0, column=2, sticky="w")
        self._t(ttk.Button(file_buttons, command=self.new_file), "New file").pack(side="left")
        self._t(ttk.Button(file_buttons, command=self.show_guide), "Molecule guide").pack(side="left", padx=(4, 0))
        self._t(ttk.Button(file_buttons, command=self.choose_script), "Browse...").pack(side="left", padx=4)
        self._t(ttk.Button(file_buttons, command=self.save), "Save").pack(side="left")
        self._t(ttk.Button(file_buttons, command=self.save_as), "Save as...").pack(side="left", padx=(4, 0))

        #第二行: 輸出資料夾 (和輸入檔同一個 / 自己指定)
        self._t(ttk.Label(top), "Output folder:").grid(row=1, column=0, sticky="w", pady=(6, 0))
        out_row = ttk.Frame(top)
        out_row.grid(row=1, column=1, sticky="ew", padx=4, pady=(6, 0))
        out_row.columnconfigure(2, weight=1)
        self.output_mode = tk.StringVar(value=self.config.get("output_mode", settings["output_mode"]))
        self._t(ttk.Radiobutton(out_row, value="same", variable=self.output_mode,
                                command=self.output_mode_changed), "Same as input file").grid(row=0, column=0)
        self._t(ttk.Radiobutton(out_row, value="custom", variable=self.output_mode,
                                command=self.output_mode_changed), "Custom:").grid(row=0, column=1, padx=(10, 4))
        self.output_var = tk.StringVar(value=self.config.get("output_folder", settings["output_folder"]))
        self.output_entry = ttk.Entry(out_row, textvariable=self.output_var)
        self.output_entry.grid(row=0, column=2, sticky="ew")
        self.output_button = self._t(ttk.Button(top, command=self.choose_output_folder), "Browse...")
        self.output_button.grid(row=1, column=2, sticky="w", pady=(6, 0))

        #按鈕列
        buttons = ttk.Frame(root, padding=(8, 0, 8, 8))
        buttons.pack(fill="x")
        #Run = 綠色, Stop = 紅色 (不能按的時候是灰色)
        self.run_button = self._t(ColorButton(buttons, "#2e8b57", "#246e45", command=self.run, state="disabled"), "Run")
        self.run_button.pack(side="left")
        self.stop_button = self._t(ColorButton(buttons, "#c0392b", "#9e2f23", command=self.stop, state="disabled"), "Stop")
        self.stop_button.pack(side="left", padx=4)
        self._t(ttk.Button(buttons, command=self.start_check), "Check input").pack(side="left")
        self._t(ttk.Button(buttons, command=self.open_output_folder), "Open output folder").pack(side="left", padx=4)
        self._t(ttk.Button(buttons, command=self.show_results), "Results plot").pack(side="left")
        self._t(ttk.Button(buttons, command=self.save_output), "Save output as...").pack(side="right")
        self._t(ttk.Button(buttons, command=self.clear_output), "Clear output").pack(side="right", padx=4)
        self._t(ttk.Button(buttons, command=self.show_app_guide), "App guide").pack(side="right", padx=(0, 16))

        #語言切換 (English / 中文), 選了馬上換, 並記在設定檔
        self.language_box = ttk.Combobox(buttons, state="readonly", width=9,
                                         values=list(i18n.LANGUAGES.values()))
        self.language_box.set(i18n.LANGUAGES[i18n.language()])
        self.language_box.bind("<<ComboboxSelected>>", lambda e: self.change_language())
        self.language_box.pack(side="right", padx=(0, 16))
        self._t(ttk.Label(buttons), "Language:").pack(side="right", padx=(0, 4))

        #中間: 兩個分頁
        #  Input : 左上是輸入檔編輯器 (左邊有行號), 左下是檢查結果, 右邊是 3D 分子預覽
        #  Output: 計算輸出
        #(左右、上下之間的分隔線都可以用滑鼠拖曳調整大小)
        self.tabs = ttk.Notebook(root)
        self.tabs.pack(fill="both", expand=True, padx=8)

        input_side = ttk.PanedWindow(self.tabs, orient="horizontal")
        self.tabs.add(input_side, text=tr("Input"))
        input_pane = ttk.PanedWindow(input_side, orient="vertical")
        input_side.add(input_pane, weight=3)
        self.preview = MoleculeView(input_side)
        input_side.add(self.preview.frame, weight=2)
        editor_frame = self._make_editor(input_pane, mono)
        input_pane.add(editor_frame, weight=4)

        check_frame = ttk.Frame(input_pane)
        input_pane.add(check_frame, weight=1)
        self.check_tree = ttk.Treeview(check_frame, columns=("line", "message"),
                                       show="headings", height=5)
        self.check_tree.heading("line", text=tr("Line"))
        self.check_tree.heading("message", text=tr("Check result"))
        self.check_tree.column("line", width=60, anchor="center", stretch=False)
        self.check_tree.column("message", width=900)
        self.check_tree.tag_configure("error", foreground="#c0392b")
        self.check_tree.tag_configure("warning", foreground="#b9770e")
        self.check_tree.tag_configure("ok", foreground="#1e8449")
        self.check_tree.tag_configure("info", foreground="#1f5fbf")
        check_scroll = ttk.Scrollbar(check_frame, orient="vertical", command=self.check_tree.yview)
        self.check_tree.configure(yscrollcommand=check_scroll.set)
        self.check_tree.pack(side="left", fill="both", expand=True)
        check_scroll.pack(side="right", fill="y")
        self.check_tree.bind("<<TreeviewSelect>>", self.jump_to_line)
        self.show_hint()

        output_frame, self.output_text = self._make_text(self.tabs, mono)
        self.tabs.add(output_frame, text=tr("Output"))
        self.output_text.tag_configure("info", foreground="#1f5fbf")
        self.output_text.tag_configure("error", foreground="#c0392b")

        #下方: 狀態列 (左: 已花的時間 + 預估完成時間) + 進度 (右: 現在在算什麼 + 0 ~ 100% 的進度條)
        #  掃描: 輸出裡有 "[3/9]" 這種行 -> 第幾點, 用每點平均時間估計剩下的時間
        #  其他: 從每一圈印出的收斂量估計 (見 progress.py)
        status_bar = ttk.Frame(root, padding=(8, 4))
        status_bar.pack(fill="x", side="bottom", before=self.tabs)   # 固定在最下面, 視窗變小時也不會被擠掉
        self.status_var = tk.StringVar()
        self.set_status("Looking for Python with PySCF ...")
        ttk.Label(status_bar, textvariable=self.status_var, anchor="w").pack(side="left", fill="x", expand=True)
        self.progress = ttk.Progressbar(status_bar, length=320, maximum=100)
        self.progress.pack(side="right")
        self.progress_var = tk.StringVar()
        ttk.Label(status_bar, textvariable=self.progress_var, anchor="e").pack(side="right", padx=8)

        #整個視窗都可以拖放檔案進來
        if TkinterDnD:
            for widget in [root, self.editor, self.output_text, self.check_tree]:
                widget.drop_target_register(DND_FILES)
                widget.dnd_bind("<<Drop>>", self.on_drop)

        root.bind("<Control-s>", lambda event: self.save())
        root.bind("<F1>", lambda event: self.show_app_guide())
        self.output_mode_changed()
        root.protocol("WM_DELETE_WINDOW", self.on_close)
        self.start_find_python()

        if settings["start_script"]:
            self.load_script(settings["start_script"])

    #元件的文字用 tr(key) 設定, 並記下來 (換語言時重設)
    def _t(self, widget, key):
        widget.configure(text=tr(key))
        self._texts.append((widget, key))
        return widget

    #狀態列 / 進度文字: 記下英文和參數, 換語言時可以重新翻譯
    def set_status(self, key, **kwargs):
        self._status = (key, kwargs)
        self.status_var.set(tr(key, **kwargs) if key else "")

    def set_progress(self, key, **kwargs):
        self._progress_text = (key, kwargs)
        self.progress_var.set(tr(key, **kwargs) if key else "")

    #輸入檔欄位: 有檔名顯示路徑, 沒有的話顯示 (no file) / (new file, not saved yet)
    def set_script_label(self, key=None):
        if key:
            self._script_label = (key, {})
            self.script_var.set(tr(key))
        else:
            self._script_label = None
            self.script_var.set(str(self.script_path))

    #檢查結果的清單還沒有東西時的提示
    def show_hint(self):
        hint = ("Click New file to start a new input, or drag an input file (.inp) into this window."
                if TkinterDnD else "Click New file to start a new input, or Browse... to open one.")
        self.check_tree.delete(*self.check_tree.get_children())
        self.check_tree.insert("", "end", values=("", tr(hint)), tags=("info",))

    #切換語言: 主視窗的文字全部重設; 開著的指南視窗換成那個語言的版本
    def change_language(self):
        names = {v: k for k, v in i18n.LANGUAGES.items()}
        code = names[self.language_box.get()]
        if code == i18n.language():
            return
        i18n.set_language(code)
        self.config["language"] = code
        save_config(self.config)
        for widget, key in self._texts:
            widget.configure(text=tr(key))
        self.tabs.tab(0, text=tr("Input"))
        self.tabs.tab(1, text=tr("Output"))
        self.check_tree.heading("line", text=tr("Line"))
        self.check_tree.heading("message", text=tr("Check result"))
        key, kwargs = self._status
        self.set_status(key, **kwargs)
        key, kwargs = self._progress_text
        self.set_progress(key, **kwargs)
        if self._script_label:
            self.set_script_label(self._script_label[0])
        self.update_title()
        self.preview.retranslate()
        #檢查結果用新的語言重新檢查 (訊息是檢查程式產生的)
        if self.check is not None and self.python and self.editor_content().strip():
            self.start_check()
        elif not self.editor_content().strip():
            self.show_hint()
        for attr, title, files in [("_guide", "Molecule guide", GUIDE_FILES),
                                   ("_app_guide", "App guide", APP_GUIDE_FILES)]:
            window = getattr(self, attr, None)
            if window is not None and window.winfo_exists():
                window.destroy()
                self._show_text_window(attr, title, files)

    #編輯器 = 左邊的行號欄 + 可以打字的文字框 + 捲軸
    #行號欄跟著文字框一起捲動 (文字框捲動時, 把同樣的位置告訴行號欄)
    def _make_editor(self, parent, font):
        frame = ttk.Frame(parent)
        self.gutter = tk.Text(frame, width=4, font=font, state="disabled", takefocus=0,
                              background="#f0f0f0", foreground="#999999", relief="flat",
                              padx=4, cursor="arrow")
        self.editor = tk.Text(frame, wrap="none", font=font, undo=True, maxundo=-1)
        yscroll = ttk.Scrollbar(frame, orient="vertical", command=self.editor.yview)
        xscroll = ttk.Scrollbar(frame, orient="horizontal", command=self.editor.xview)

        def on_scroll(first, last):
            yscroll.set(first, last)
            self.gutter.yview_moveto(first)

        self.editor.configure(yscrollcommand=on_scroll, xscrollcommand=xscroll.set)
        self.gutter.grid(row=0, column=0, sticky="ns")
        self.editor.grid(row=0, column=1, sticky="nsew")
        yscroll.grid(row=0, column=2, sticky="ns")
        xscroll.grid(row=1, column=1, sticky="ew")
        frame.rowconfigure(0, weight=1)
        frame.columnconfigure(1, weight=1)

        #在行號欄上滾滑鼠滾輪 = 捲動文字框
        self.gutter.bind("<MouseWheel>", lambda e: (self.editor.yview_scroll(int(-e.delta / 120) * 3, "units"), "break")[1])

        self.editor.tag_configure("errline", background="#fde2e2")
        self.editor.tag_configure("warnline", background="#fff4cc")
        self.editor.tag_configure("jump", background="#cfe3ff")
        self.editor.tag_raise("jump")
        self.editor.bind("<<Modified>>", self.on_edit)
        self.editor.bind("<Tab>", lambda e: (self.editor.insert("insert", "    "), "break")[1])   # Tab = 4 個空白
        return frame

    #唯讀的文字框 + 捲軸, 回傳 (外框, 文字框)
    @staticmethod
    def _make_text(parent, font):
        frame = ttk.Frame(parent)
        text = tk.Text(frame, wrap="none", font=font, state="disabled")
        yscroll = ttk.Scrollbar(frame, orient="vertical", command=text.yview)
        xscroll = ttk.Scrollbar(frame, orient="horizontal", command=text.xview)
        text.configure(yscrollcommand=yscroll.set, xscrollcommand=xscroll.set)
        text.grid(row=0, column=0, sticky="nsew")
        yscroll.grid(row=0, column=1, sticky="ns")
        xscroll.grid(row=1, column=0, sticky="ew")
        frame.rowconfigure(0, weight=1)
        frame.columnconfigure(0, weight=1)
        return frame, text

    #在唯讀文字框裡加字 (要先打開, 寫完再鎖回去)
    @staticmethod
    def _write(text, content, tag=None, replace=False):
        text.configure(state="normal")
        if replace:
            text.delete("1.0", "end")
        text.insert("end", content, tag)
        text.configure(state="disabled")

    ##########################################################################
    # 第四段  開檔 / 新檔 / 存檔 / 拖放 / 編輯器 / 檢查
    ##########################################################################

    #在背景找 Python (要 import pyscf, 會花一兩秒, 不要卡住視窗)
    def start_find_python(self):
        found = {}
        thread = threading.Thread(
            target=lambda: found.update(result=find_python(self.settings["python"])), daemon=True)
        thread.start()

        def wait():
            if thread.is_alive():
                self.root.after(100, wait)
                return
            self.python, version = found["result"]
            if self.python:
                self.set_status("Ready.  PySCF {version}  ({python})", version=version, python=self.python)
                self.run_button.configure(state="normal")
                if self.editor_content().strip():
                    self.start_check()
            else:
                self.set_status("No Python with PySCF found.")
                messagebox.showerror("PySCF GUI", tr("No Python with PySCF found.\nInstall it with:  pip install pyscf"))
        wait()

    #編輯器裡現在的內容
    def editor_content(self):
        return self.editor.get("1.0", "end-1c")

    #和上次存檔的內容不一樣 = 還沒存檔
    def is_dirty(self):
        return self.editor_content() != self.saved_text

    def update_title(self):
        name = self.script_path.name if self.script_path else tr("Untitled")
        mark = " *" if self.is_dirty() else ""
        self.root.title(f"PySCF GUI - {name}{mark}")

    #更新行號 (行數有變才重寫)
    def update_gutter(self):
        n_lines = int(self.editor.index("end-1c").split(".")[0])
        if n_lines == getattr(self, "_gutter_lines", None):
            return
        self._gutter_lines = n_lines
        self.gutter.configure(state="normal", width=max(3, len(str(n_lines))) + 1)
        self.gutter.delete("1.0", "end")
        self.gutter.insert("1.0", "\n".join(str(i) for i in range(1, n_lines + 1)))
        self.gutter.configure(state="disabled")
        self.gutter.yview_moveto(self.editor.yview()[0])

    #編輯器內容改變時: 更新行號、標題; 停止打字一段時間後自動檢查
    def on_edit(self, event=None):
        if not self.editor.edit_modified():
            return
        self.editor.edit_modified(False)            # 重設旗標, 下一次修改才會再觸發
        self.update_gutter()
        self.update_title()
        if self._check_timer:
            self.root.after_cancel(self._check_timer)
        self._check_timer = self.root.after(self.settings["check_delay_ms"], self.start_check)

    #把文字放進編輯器 (開檔 / 新檔時用)
    def set_editor(self, text, saved_text):
        self.saved_text = saved_text
        self.editor.delete("1.0", "end")
        self.editor.insert("1.0", text)
        self.editor.edit_reset()                    # 開新檔案後, 不能 Ctrl+Z 回到上一個檔案的內容
        self.editor.mark_set("insert", "1.0")
        self.editor.see("1.0")
        self.tabs.select(0)
        self.on_edit()

    #有沒存的修改時先問要不要存; 回傳 False = 使用者按取消
    def confirm_discard(self):
        if not self.is_dirty():
            return True
        answer = messagebox.askyesnocancel("PySCF GUI", tr("Save changes to the current input file?"))
        if answer is None:
            return False
        if answer:
            return self.save()
        return True

    #新檔案: 先跳出勾選視窗 (方法 / 結果), 按 Create 後把產生的輸入檔放進編輯器, 還沒有檔名
    def new_file(self):
        if not self.confirm_discard():
            return
        options = dict(input_builder.DEFAULT_OPTIONS)
        options.update(self.config.get("new_file_options", {}))
        NewFileDialog(self.root, options, self.create_new_file, self.show_guide)

    def create_new_file(self, options):
        self.config["new_file_options"] = options          # 記住這次的勾選, 下次預設一樣
        save_config(self.config)
        self.script_path = None
        self.set_script_label("(new file, not saved yet)")
        self.set_editor(input_builder.build_input(options), saved_text="")

    #分子的教材 (molecule_guide.txt), 開在另一個視窗, 可以邊看邊寫
    def show_guide(self):
        self._show_text_window("_guide", "Molecule guide", GUIDE_FILES)

    #App 的使用指南 (app_guide.txt)
    def show_app_guide(self):
        self._show_text_window("_app_guide", "App guide", APP_GUIDE_FILES)

    #在另一個視窗顯示一個文字檔 (唯讀, 現在語言的版本); 已經開著的話就拉到最上面, 不要開第二個
    def _show_text_window(self, attr, title, files):
        path = files[i18n.language()]
        window = getattr(self, attr, None)
        if window is not None and window.winfo_exists():
            window.lift()
            return
        window = tk.Toplevel(self.root)
        setattr(self, attr, window)
        window.title(tr(title))
        window.geometry("820x700")
        frame, text = self._make_text(window, ("Consolas", self.settings["font_size"]))
        frame.pack(fill="both", expand=True)
        try:
            content = path.read_text(encoding="utf-8")
        except OSError:
            content = tr("Cannot read {path}", path=path)
        self._write(text, content)

    def choose_script(self):
        if not self.confirm_discard():
            return
        start = self.settings["input_folder"] or self.config.get("last_input_folder") or str(HERE)
        path = filedialog.askopenfilename(
            title=tr("Choose a PySCF input file"), initialdir=start,
            filetypes=[(tr("PySCF input"), "*.inp *.py"), (tr("All files"), "*.*")])
        if path:
            self.load_script(path)

    #拖進來的檔案: tkinterdnd2 給的是一串路徑 (有空格的路徑會用 {} 包起來), 只取第一個
    def on_drop(self, event):
        paths = self.root.tk.splitlist(event.data)
        if paths and Path(paths[0]).is_file() and self.confirm_discard():
            self.load_script(paths[0])
        return event.action

    def load_script(self, path):
        self.script_path = Path(path).resolve()
        self.set_script_label()
        text = self.script_path.read_text(encoding="utf-8", errors="replace")
        self.set_editor(text, saved_text=text)
        self.config["last_input_folder"] = str(self.script_path.parent)
        save_config(self.config)

    #存檔; 回傳 True = 存好了
    def save(self):
        if self.script_path is None:
            return self.save_as()
        text = self.editor_content()
        try:
            self.script_path.write_text(text, encoding="utf-8")
        except OSError as error:
            messagebox.showerror("PySCF GUI", tr("Cannot save:\n{error}", error=error))
            return False
        self.saved_text = text
        self.update_title()
        self.set_status("Saved {path}", path=self.script_path)
        return True

    def save_as(self):
        start = (str(self.script_path.parent) if self.script_path else
                 self.config.get("last_input_folder") or str(HERE))
        name = self.script_path.name if self.script_path else "new_input.inp"
        path = filedialog.asksaveasfilename(
            title=tr("Save input file"), initialdir=start, initialfile=name, defaultextension=".inp",
            filetypes=[(tr("PySCF input"), "*.inp"), (tr("Python script"), "*.py"), (tr("All files"), "*.*")])
        if not path:
            return False
        self.script_path = Path(path).resolve()
        self.set_script_label()
        self.config["last_input_folder"] = str(self.script_path.parent)
        save_config(self.config)
        return self.save()

    #開始檢查編輯器裡的內容 (在背景跑, 跑完把結果放進下面的清單)
    #then: 檢查完要接著做的事 (Run 會用到)
    def start_check(self, then=None):
        self._check_timer = None
        text = self.editor_content()
        if self.python is None or not text.strip():
            return
        for tag in ["errline", "warnline", "jump"]:
            self.editor.tag_remove(tag, "1.0", "end")
        self.check_tree.delete(*self.check_tree.get_children())
        self.check_tree.insert("", "end", values=("", tr("Checking input ...")), tags=("info",))
        #上一個檢查還有等著做的事 (例如按了 Run) 還沒做: 交給這個新的檢查, 不然會被丟掉
        if then is None and self.check is not None and getattr(self.check, "then", None):
            then = self.check.then
        self.check = InputCheck(self.python, text, self.settings["check_timeout"])
        self.check.text = text
        self.check.then = then
        self.poll_check(self.check)

    def poll_check(self, check):
        if check is not self.check:                 # 已經有更新的檢查, 這個結果不要了
            return
        if not check.finished():
            self.root.after(200, lambda: self.poll_check(check))
            return
        self.check_tree.delete(*self.check_tree.get_children())
        results = check.results
        n_error = sum(r["level"] == "error" for r in results)
        n_warning = sum(r["level"] == "warning" for r in results)
        for r in results:
            line = r["line"] or ""
            self.check_tree.insert("", "end", values=(line, r["message"]), tags=(r["level"],))
            if r["line"] and r["level"] in ("error", "warning"):
                tag = "errline" if r["level"] == "error" else "warnline"
                self.editor.tag_add(tag, f"{r['line']}.0", f"{r['line']}.0 lineend + 1c")
        if n_error == 0 and n_warning == 0:
            self.set_status("Check passed: no errors.")
        else:
            self.set_status("Check: {errors} error(s), {warnings} warning(s).", errors=n_error, warnings=n_warning)
        self.check_tree.insert("", 0, values=("", self.status_var.get()), tags=("error" if n_error else "ok",))
        self.update_preview(check)
        then, check.then = check.then, None        # 只做一次
        if then:
            then()

    #3D 預覽: 檢查時建好的第一個分子 (掃描時 = 第一個點)
    #這次沒建成 (有錯誤) 的話, 保留上一次的結構, 標題註明
    def update_preview(self, check):
        found = [r for r in check.results if r.get("atoms")]
        if found:
            formula = found[0].get("formula", "")
            where = tr("  (first scan point)") if "def build_molecule" in check.text else ""
            self.preview.show(found[0]["atoms"], title=f"{formula}{where}")
            self._preview_formula = formula
        elif self.preview.atoms is not None:
            self.preview.title_var.set(getattr(self, "_preview_formula", "") + tr("  (last valid structure)"))
        else:
            self.preview.clear(tr("Fix the errors to see the structure"))

    #點檢查結果 -> 編輯器跳到那一行
    def jump_to_line(self, event):
        selected = self.check_tree.selection()
        if not selected:
            return
        line = self.check_tree.item(selected[0], "values")[0]
        if not line:
            return
        self.editor.tag_remove("jump", "1.0", "end")
        self.editor.tag_add("jump", f"{line}.0", f"{line}.0 lineend + 1c")
        self.editor.see(f"{line}.0")
        self.editor.mark_set("insert", f"{line}.0")

    ##########################################################################
    # 第五段  輸出資料夾
    ##########################################################################

    def output_mode_changed(self):
        state = "normal" if self.output_mode.get() == "custom" else "disabled"
        self.output_entry.configure(state=state)
        self.output_button.configure(state=state)

    def choose_output_folder(self):
        path = filedialog.askdirectory(title=tr("Choose output folder"),
                                       initialdir=self.output_var.get() or str(HERE))
        if path:
            self.output_var.set(str(Path(path)))

    #這次計算的輸出資料夾
    def output_folder(self):
        if self.output_mode.get() == "custom":
            return Path(self.output_var.get().strip())
        return self.script_path.parent

    #結果圖: 掃描的能量曲線 / 位能面、結構最佳化每一步的能量; 都可以看對應的結構、播放動畫
    def show_results(self):
        if self.script_path is None:
            messagebox.showinfo("PySCF GUI", tr("Open or write an input file first."))
            return
        if self.output_mode.get() == "custom" and self.output_var.get().strip():
            folder = Path(self.output_var.get().strip())
        else:
            folder = self.script_path.parent
        open_results(self.root, folder, self.script_path.stem)

    def open_output_folder(self):
        if self.output_mode.get() == "custom" and self.output_var.get().strip():
            folder = Path(self.output_var.get().strip())
        elif self.script_path:
            folder = self.script_path.parent
        else:
            return
        if folder.is_dir():
            os.startfile(folder)

    ##########################################################################
    # 第六段  執行 / 中斷 / 存檔
    ##########################################################################

    #按 Run: 先存檔 -> 確定檢查是最新的內容 -> 有錯的話先問 -> 開始計算
    def run(self):
        if not self.editor_content().strip():
            messagebox.showwarning("PySCF GUI", tr("Open or write an input file first."))
            return
        if self.calculation and self.calculation.is_running():
            return
        if self.output_mode.get() == "custom" and not self.output_var.get().strip():
            messagebox.showwarning("PySCF GUI", tr("Choose an output folder first."))
            return
        if (self.script_path is None or self.is_dirty()) and not self.save():
            return
        #檢查還沒跑完, 或檢查的不是現在的內容: 先檢查, 檢查完自動接著 Run
        if self.check is None or self.check.text != self.editor_content() or not self.check.finished():
            if self._check_timer:
                self.root.after_cancel(self._check_timer)
            self.start_check(then=self.run)
            return
        if any(r["level"] == "error" for r in self.check.results):
            if not messagebox.askyesno("PySCF GUI", tr("The input check found errors.\nRun anyway?")):
                return

        folder = self.output_folder()
        try:
            folder.mkdir(parents=True, exist_ok=True)
        except OSError as error:
            messagebox.showerror("PySCF GUI", tr("Cannot create output folder:\n{error}", error=error))
            return
        out_file = folder / (self.script_path.stem + ".out")

        #記住輸出資料夾的設定, 下次開啟沿用
        self.config.update(output_mode=self.output_mode.get(), output_folder=self.output_var.get().strip())
        save_config(self.config)

        stamp = time.strftime("%Y-%m-%d %H:%M:%S")
        header = (f"=== {stamp}  Run {self.script_path} ===\n"
                  f"=== Output file: {out_file} ===\n")
        self._write(self.output_text, header, "info")
        self.calculation = Calculation(self.python, self.script_path, folder, out_file)
        try:
            self.calculation.start(header)
        except OSError as error:
            self._write(self.output_text, tr("Cannot start: {error}", error=error) + "\n", "error")
            return

        self.tabs.select(1)
        self.run_button.configure(state="disabled")
        self.stop_button.configure(state="normal")
        self.estimator = ProgressEstimator(self.editor_content())   # 估計進度和剩下的時間
        self.progress.configure(mode="determinate", value=0)
        self.set_progress("Starting ...")
        self.poll_output()

    #每隔一小段時間, 把 queue 裡的輸出搬到視窗上, 並更新經過時間
    def poll_output(self):
        calc = self.calculation
        new_text = []
        while not calc.lines.empty():
            new_text.append(calc.lines.get())
        for line in new_text:
            self.estimator.feed(line, calc.elapsed())
        if new_text:
            at_bottom = self.output_text.yview()[1] >= 0.999
            self._write(self.output_text, "".join(new_text))
            if at_bottom:                              # 使用者往上捲的時候不要硬跳到最下面
                self.output_text.see("end")

        if calc.is_running() or not calc.lines.empty():
            self.update_progress(calc)
            self.root.after(self.settings["refresh_ms"], self.poll_output)
        else:
            self.finish()

    def finish(self):
        calc = self.calculation
        code = calc.process.returncode
        used = format_seconds(calc.elapsed())
        if calc.stopped_by_user:
            message, tag = tr("Stopped by user after {time}.", time=used), "error"
        elif code == 0:
            message, tag = tr("Finished in {time}.", time=used), "info"
        else:
            message, tag = tr("Failed (exit code {code}) after {time}.", code=code, time=used), "error"
        calc.close(f"=== {message} ===\n")
        self._write(self.output_text, f"=== {message} ===\n=== Saved: {calc.out_file} ===\n", tag)
        if has_results(calc.out_file.parent, calc.out_file.stem):
            self._write(self.output_text, "=== " + tr("Press Results plot to see the energy curve and the structures.")
                        + " ===\n", "info")
        self._write(self.output_text, "\n")
        self.output_text.see("end")
        self.set_status("{message}  Output: {path}", message=message, path=calc.out_file)
        self.run_button.configure(state="normal")
        self.stop_button.configure(state="disabled")
        if code == 0 and not calc.stopped_by_user:
            self.progress.configure(value=100)
            self.set_progress("Done")
        else:
            #失敗或中斷: 進度停在算到的地方
            self.progress.configure(value=100 * self.estimator.fraction())
            self.set_progress("Stopped" if calc.stopped_by_user else "Failed")

    #進度條 (0 ~ 100%) + 右邊顯示現在在算什麼; 左邊的狀態列顯示已花的時間和預估完成的時間 (幾點幾分)
    def update_progress(self, calc):
        est = self.estimator
        used = calc.elapsed()
        percent = 100 * est.fraction()
        self.progress.configure(value=percent)
        key, kwargs = est.stage_text()
        self.set_progress("{what}   {percent}%", what=tr(key, **kwargs), percent=f"{percent:.0f}")
        left = est.seconds_left(used)
        if left is None:
            self.set_status("Running {name} ...  elapsed {time}  |  estimated finish: estimating ...",
                            name=self.script_path.name, time=format_seconds(used))
        else:
            self.set_status("Running {name} ...  elapsed {time}  |  estimated finish {clock} (about {left} left)",
                            name=self.script_path.name, time=format_seconds(used),
                            clock=finish_clock(left), left=format_seconds(left))

    def stop(self):
        if self.calculation:
            self.calculation.stop()

    def clear_output(self):
        self._write(self.output_text, "", replace=True)

    def save_output(self):
        name = (self.script_path.stem if self.script_path else "pyscf") + "_output.txt"
        path = filedialog.asksaveasfilename(title=tr("Save output"), initialfile=name, defaultextension=".txt")
        if path:
            Path(path).write_text(self.output_text.get("1.0", "end-1c"), encoding="utf-8")

    def on_close(self):
        if self.calculation and self.calculation.is_running():
            if not messagebox.askyesno("PySCF GUI", tr("A calculation is running. Stop it and quit?")):
                return
            self.calculation.stop()
        elif not self.confirm_discard():
            return
        self.root.destroy()


##############################################################################
# 第七段  New file 的勾選視窗
##############################################################################

#三個區塊: 1. 分子 (單一結構或掃描; 掃描時填變數的範圍)  2. 計算方法  3. 要印出 / 存下的結果
#按 Create 時把勾選的結果 (dict) 交給 on_create
class NewFileDialog(tk.Toplevel):

    #(選項名稱, 畫面上的文字)
    PRINT_ITEMS = [
        ("energy_ev", "Energy also in eV"),
        ("energy_kcal", "Energy also in kcal/mol"),
        ("energy_cm", "Energy also in cm⁻¹"),
        ("orbitals", "Orbital energies + HOMO / LUMO"),
        ("mulliken", "Mulliken charges"),
        ("dipole", "Dipole moment"),
        ("cas_occ", "CASSCF natural occupations"),
    ]
    SAVE_ITEMS = [
        ("save_energy", "Energy  →  <input name>_energy.txt"),
        ("save_xyz", "Geometry  →  <input name>.xyz"),
        ("save_molden", "Orbitals  →  <input name>.molden  (view in Jmol / Avogadro)"),
        ("save_chk", "Checkpoint  →  <input name>.chk  (restart later)"),
    ]

    def __init__(self, parent, options, on_create, show_guide):
        super().__init__(parent)
        self.on_create = on_create
        self.title(tr("New input file"))
        self.transient(parent)
        self.resizable(False, False)
        body = ttk.Frame(self, padding=12)
        body.pack(fill="both", expand=True)

        #1. 分子: 單一結構 / 掃描; 掃描時填變數名稱、起點、終點、點數 (最多 3 個變數)
        box1 = ttk.LabelFrame(body, text=tr(" 1. Molecule "), padding=8)
        box1.pack(fill="x")
        top1 = ttk.Frame(box1)
        top1.pack(fill="x")
        self.job = tk.StringVar(value=options["job"])
        ttk.Radiobutton(top1, text=tr("Scan"), value="scan", variable=self.job,
                        command=self.update_state).pack(side="left")
        ttk.Radiobutton(top1, text=tr("Single structure"), value="single", variable=self.job,
                        command=self.update_state).pack(side="left", padx=(14, 0))
        ttk.Button(top1, text=tr("Molecule guide"), command=show_guide).pack(side="right")
        ttk.Button(top1, text=tr("Paste coordinates ..."),
                   command=lambda: self.pick_molecule(PasteCoordinates)).pack(side="right", padx=(6, 0))
        ttk.Button(top1, text=tr("Periodic table ..."),
                   command=lambda: self.pick_molecule(MoleculePicker)).pack(side="right", padx=(6, 0))

        #選了哪個分子 (None = 水分子範例, 自己在編輯區改)
        self.molecule = options.get("molecule")
        which = ttk.Frame(box1)
        which.pack(fill="x", pady=(6, 0))
        self.molecule_label = ttk.Label(which, foreground="#1f5fbf")
        self.molecule_label.pack(side="left")
        self.example_button = ttk.Button(which, text=tr("Back to the water example"),
                                         command=lambda: self.set_molecule(None))

        #掃描的表格: 選了分子時, 第一欄選要掃描的鍵長 / 鍵角
        table = ttk.Frame(box1)
        table.pack(fill="x", pady=(8, 0))
        for col, text in enumerate(["Bond / angle", "Scan variable", "Start", "End", "Points"]):
            ttk.Label(table, text=tr(text)).grid(row=0, column=col, sticky="w", padx=(0, 8))
        self.scan_vars = []
        self.scan_entries = []
        self.coord_boxes = []
        self.coord_values = []
        for r, values in enumerate(options["scan_vars"][:3], start=1):
            values = list(values) + [None] * (5 - len(values))      # 舊的設定沒有座標欄
            coord_var = tk.StringVar()
            box = ttk.Combobox(table, textvariable=coord_var, width=18, state="readonly")
            box.grid(row=r, column=0, sticky="w", padx=(0, 8), pady=1)
            box.bind("<<ComboboxSelected>>", lambda e, row=r - 1: self.coordinate_chosen(row))
            self.coord_boxes.append(box)
            self.coord_values.append(coord_var)
            row_vars = [tk.StringVar(value=str(v)) for v in values[:4]]
            for col, (var, width) in enumerate(zip(row_vars, [14, 10, 10, 7]), start=1):
                entry = ttk.Entry(table, textvariable=var, width=width)
                entry.grid(row=r, column=col, sticky="w", padx=(0, 8), pady=1)
                self.scan_entries.append(entry)
                var.trace_add("write", lambda *args: self.update_state())
            self.scan_vars.append(row_vars)
        self.total_label = ttk.Label(table, foreground="#1f5fbf")
        self.total_label.grid(row=1, column=5, sticky="w", padx=(8, 0))
        self.scan_note = ttk.Label(box1, foreground="#666666")
        self.scan_note.pack(anchor="w", pady=(6, 0))
        self.single_note = ttk.Label(box1, foreground="#666666")

        #2. 計算方法
        box2 = ttk.LabelFrame(body, text=tr(" 2. Method "), padding=8)
        box2.pack(fill="x", pady=8)
        self.method = tk.StringVar(value=options["method"])
        methods = ttk.Frame(box2)
        methods.grid(row=0, column=0, columnspan=4, sticky="w")
        for m in input_builder.METHODS:
            ttk.Radiobutton(methods, text=m, value=m, variable=self.method,
                            command=self.update_state).pack(side="left", padx=(0, 14))

        ttk.Label(box2, text=tr("Reference:")).grid(row=1, column=0, sticky="w", pady=(8, 0))
        self.reference_names = {k: tr(v) for k, v in input_builder.REFERENCES.items()}
        self.reference = ttk.Combobox(box2, state="readonly", width=30,
                                      values=list(self.reference_names.values()))
        self.reference.set(self.reference_names[options["reference"]])
        self.reference.grid(row=1, column=1, sticky="w", pady=(8, 0), padx=4)
        self.reference.bind("<<ComboboxSelected>>", lambda e: self.update_state())

        ttk.Label(box2, text=tr("DFT functional:")).grid(row=2, column=0, sticky="w", pady=(6, 0))
        self.xc = ttk.Combobox(box2, width=30, values=input_builder.FUNCTIONALS)
        self.xc.set(options["xc"])
        self.xc.grid(row=2, column=1, sticky="w", pady=(6, 0), padx=4)

        ttk.Label(box2, text=tr("CASSCF active orbitals:")).grid(row=3, column=0, sticky="w", pady=(6, 0))
        self.ncas = tk.IntVar(value=options["ncas"])
        self.ncas_box = ttk.Spinbox(box2, from_=1, to=30, width=6, textvariable=self.ncas)
        self.ncas_box.grid(row=3, column=1, sticky="w", pady=(6, 0), padx=4)
        ttk.Label(box2, text=tr("active electrons:")).grid(row=3, column=2, sticky="e", pady=(6, 0))
        self.nelecas = tk.IntVar(value=options["nelecas"])
        self.nelecas_box = ttk.Spinbox(box2, from_=1, to=30, width=6, textvariable=self.nelecas)
        self.nelecas_box.grid(row=3, column=3, sticky="w", pady=(6, 0), padx=4)

        #結構最佳化 (只有單一結構; 用上面選的方法, 先最佳化再算結果)
        self.checks = {}
        self.check_buttons = {}
        self.always_on = tk.BooleanVar(value=True)           # 掃描時「結構」勾選框用 (一定存)
        self.checks["optimize"] = tk.BooleanVar(value=options.get("optimize", False))
        self.check_buttons["optimize"] = ttk.Checkbutton(
            box2, text=tr("Optimize the geometry first (energy minimization, needs geomeTRIC)"),
            variable=self.checks["optimize"], command=self.update_state)
        self.check_buttons["optimize"].grid(row=4, column=0, columnspan=4, sticky="w", pady=(8, 0))

        #3. 結果
        box3 = ttk.LabelFrame(body, text=tr(" 3. Results "), padding=8)
        box3.pack(fill="x")
        self.print_label = ttk.Label(box3)
        self.print_label.grid(row=0, column=0, columnspan=2, sticky="w")
        for i, (key, text) in enumerate(self.PRINT_ITEMS):
            self.checks[key] = tk.BooleanVar(value=options[key])
            button = ttk.Checkbutton(box3, text=tr(text), variable=self.checks[key])
            button.grid(row=1 + i // 2, column=i % 2, sticky="w", padx=(12, 24), pady=1)
            self.check_buttons[key] = button
        row = 2 + (len(self.PRINT_ITEMS) - 1) // 2
        self.save_label = ttk.Label(box3)
        self.save_label.grid(row=row, column=0, columnspan=2, sticky="w", pady=(8, 0))
        for i, (key, text) in enumerate(self.SAVE_ITEMS):
            self.checks[key] = tk.BooleanVar(value=options[key])
            button = ttk.Checkbutton(box3, text=tr(text), variable=self.checks[key])
            button.grid(row=row + 1 + i, column=0, columnspan=2, sticky="w", padx=(12, 0), pady=1)
            self.check_buttons[key] = button

        #下方: 錯誤提示 + 按鈕
        bottom = ttk.Frame(body)
        bottom.pack(fill="x", pady=(10, 0))
        self.message = ttk.Label(bottom, foreground="#c0392b")
        self.message.pack(side="left")
        ttk.Button(bottom, text=tr("Cancel"), command=self.destroy).pack(side="right")
        self.create_button = ttk.Button(bottom, text=tr("Create"), command=self.create)
        self.create_button.pack(side="right", padx=4)

        self.set_molecule(self.molecule, keep_rows=True, saved_rows=options["scan_vars"])
        self.grab_set()                                   # 這個視窗關掉之前, 不能操作主視窗
        self.create_button.focus_set()

    #週期表選分子 / 貼上座標 (window = MoleculePicker 或 PasteCoordinates; 選好之後呼叫 set_molecule)
    def pick_molecule(self, window):
        self.grab_release()
        picker = window(self, self.set_molecule)
        picker.bind("<Destroy>", lambda e: self.after(50, self._grab_again) if e.widget is picker else None)

    def _grab_again(self):
        if self.winfo_exists():
            self.grab_set()

    #換分子: 更新上面的文字、掃描表格的鍵長 / 鍵角選單; 開殼層時參考態改成 Unrestricted
    #keep_rows = True: 保留表格原本的內容 (開視窗時用上次的設定)
    def set_molecule(self, molecule, keep_rows=False, saved_rows=None):
        self.molecule = molecule
        self.coord_choices = {}                           # 選單上的文字 -> (座標, 現在的值)
        if molecule:
            atoms = molecule["atoms"]
            for name, coord, value in molecule_library.scan_coordinates(atoms):
                unit = "Å" if coord[0] == "bond" else "°"
                self.coord_choices[f"{name}  {value:.3f} {unit}"] = (coord, value)
            n = molecule_library.electrons(atoms, molecule["charge"])
            self.molecule_label.configure(
                text=tr("Molecule: {title},  {n} electrons, spin {spin}   [{source}]",
                        title=input_builder.molecule_title(molecule), n=n, spin=molecule["spin"],
                        source=source_text(molecule["source"])))
            self.example_button.pack(side="right")
            self.scan_note.configure(
                text=tr("Choose a bond length or angle for each row; Points = 1 means fixed at Start.\n"
                        "Atoms are numbered from 1 (O1, H2, ...), the same as in the generated input."))
            self.single_note.configure(text=tr("The coordinates of the chosen molecule are put in the editor."))
            #參考態: 開殼層 -> Unrestricted (CASSCF 用 Restricted open shell); 閉殼層 -> Restricted
            if molecule["spin"]:
                ref = "RO" if self.method.get() == "CASSCF" else "U"
            else:
                ref = "R"
            self.reference.set(self.reference_names[ref])
        else:
            self.molecule_label.configure(text=tr("Molecule: water example (edit it yourself in the editor)"))
            self.example_button.pack_forget()
            self.scan_note.configure(
                text=tr("Points = 1 means fixed at Start.  Example: water, row 1/2 = O-H bond lengths (Å), "
                        "row 3 = H-O-H angle (degree).\nThe molecule itself (build_molecule) is written in the editor."))
            self.single_note.configure(
                text=tr("Write the molecule yourself in the editor (a water molecule is put in as an example)."))

        labels = list(self.coord_choices)
        water_rows = [tr("O-H bond 1"), tr("O-H bond 2"), tr("H-O-H angle")]
        not_used = tr("(not used)")
        for r, box in enumerate(self.coord_boxes):
            values = [not_used] + labels if molecule else []
            box.configure(values=values, height=min(max(len(values), 1), 30))   # 選單拉長, 鍵長和鍵角全部看得到, 不用捲
            saved = saved_rows[r] if keep_rows and saved_rows and r < len(saved_rows) else None
            coord = saved[4] if saved and len(saved) > 4 else None
            if not molecule:
                self.coord_values[r].set(water_rows[r])
            elif keep_rows:
                match = [k for k, (c, _) in self.coord_choices.items() if c == coord]
                self.coord_values[r].set(match[0] if match else not_used)
            else:
                #新的分子: 第一列 = 第一根鍵 (9 點), 其他列不用
                self.coord_values[r].set(labels[0] if r == 0 and labels else not_used)
                if r == 0 and labels:
                    self.coordinate_chosen(0)
                else:
                    for var, v in zip(self.scan_vars[r], ["", 0, 0, 1]):
                        var.set(str(v))
        if not molecule and not keep_rows:                 # 回到水分子範例: 預設的表格
            for row_vars, values in zip(self.scan_vars, input_builder.DEFAULT_OPTIONS["scan_vars"]):
                for var, v in zip(row_vars, values):
                    var.set(str(v))
        self.update_state()

    #某一列選了鍵長 / 鍵角: 自動填變數名稱、起點、終點、點數
    def coordinate_chosen(self, r):
        choice = self.coord_values[r].get()
        name, start, end, points = self.scan_vars[r]
        if choice not in self.coord_choices:               # (not used)
            name.set("")
            self.update_state()
            return
        coord, value = self.coord_choices[choice]
        label = molecule_library.coordinate_name(self.molecule["atoms"], coord)
        name.set(label.replace("(", "_").replace(")", "").replace("-", "_"))   # R(O1-H2) -> R_O1_H2
        if coord[0] == "bond":                             # 鍵長: 現在的值 -0.2 到 +0.6 Å
            start.set(f"{max(value - 0.2, 0.3):.2f}")
            end.set(f"{value + 0.6:.2f}")
        else:                                              # 鍵角: 現在的值 ±20 度
            start.set(f"{max(value - 20, 1):.1f}")
            end.set(f"{min(value + 20, 180):.1f}")
        points.set("9")
        self.update_state()

    #現在的勾選 -> dict (和 input_builder.DEFAULT_OPTIONS 同樣的鍵)
    def options(self):
        names = {v: k for k, v in self.reference_names.items()}
        try:
            ncas, nelecas = int(self.ncas.get()), int(self.nelecas.get())
        except (tk.TclError, ValueError):
            ncas, nelecas = 0, 0
        opt = {"job": self.job.get(), "scan_vars": self.scan_values(),
               "method": self.method.get(), "reference": names[self.reference.get()],
               "xc": self.xc.get(), "ncas": ncas, "nelecas": nelecas, "molecule": self.molecule}
        opt.update({key: var.get() for key, var in self.checks.items()})
        return opt

    #掃描表格 -> [[名稱, 起點, 終點, 點數, 座標], ...]; 數字轉不過去的話保留文字, 讓 check_options 說哪裡錯
    def scan_values(self):
        rows = []
        for r, (name, start, end, points) in enumerate(self.scan_vars):
            row = [name.get().strip()]
            for var, kind in [(start, float), (end, float), (points, int)]:
                try:
                    row.append(kind(var.get()))
                except ValueError:
                    row.append(var.get())
            choice = self.coord_values[r].get() if hasattr(self, "coord_choices") else ""
            row.append(self.coord_choices[choice][0] if self.molecule and choice in self.coord_choices else None)
            rows.append(row)
        return rows

    #只有用得到的欄位可以改; 組合不合理時顯示原因, 不能按 Create
    def update_state(self):
        if not hasattr(self, "create_button"):           # 視窗還在建立中 (填預設值時也會觸發)
            return
        method = self.method.get()
        self.xc.configure(state="normal" if method == "DFT" else "disabled")
        cas = "normal" if method == "CASSCF" else "disabled"
        self.ncas_box.configure(state=cas)
        self.nelecas_box.configure(state=cas)
        self.check_buttons["cas_occ"].configure(state=cas)

        #掃描 / 單一結構: 表格、說明、存檔選項跟著換
        scan = self.job.get() == "scan"
        for entry in self.scan_entries:
            entry.configure(state="normal" if scan else "disabled")
        for box in self.coord_boxes:
            box.configure(state="readonly" if scan and self.molecule else "disabled")
        if scan:
            self.single_note.pack_forget()
            self.scan_note.pack(anchor="w", pady=(6, 0))
            total = 1
            for name, _, _, points, *_ in self.scan_values():
                if name and isinstance(points, int) and points > 0:
                    total *= points
            self.total_label.configure(text=tr("Total: {n} points", n=total))
            self.print_label.configure(text=tr("Columns in the scan table (the energy in Hartree is always included):"))
            self.save_label.configure(text=tr("Save to the output folder "
                                              "(the scan table <input name>_scan.csv is always saved):"))
            self.check_buttons["save_xyz"].configure(text=tr("Geometry  →  <input name>_scan.xyz  (all scan structures, always saved)"))
        else:
            self.scan_note.pack_forget()
            self.single_note.pack(anchor="w", pady=(6, 0))
            self.total_label.configure(text="")
            self.print_label.configure(text=tr("Print (the total energy in Hartree is always printed):"))
            self.save_label.configure(text=tr("Save to the output folder:"))
            self.check_buttons["save_xyz"].configure(text=tr("Geometry  →  <input name>.xyz"))
        #掃描時一定存每一點的結構 (結果圖要用): 顯示打勾、不能改; 單一結構時照自己的勾選
        self.check_buttons["save_xyz"].configure(variable=self.always_on if scan else self.checks["save_xyz"],
                                                 state="disabled" if scan else "normal")
        for key in input_builder.SCAN_ONLY_OFF:          # 掃描時不能用的存檔選項
            self.check_buttons[key].configure(state="disabled" if scan else "normal")

        problem = input_builder.check_options(self.options())
        self.message.configure(text=problem or "")
        self.create_button.configure(state="disabled" if problem else "normal")

    def create(self):
        options = self.options()
        problem = input_builder.check_options(options)
        if problem:
            self.message.configure(text=problem)
            return
        self.destroy()
        self.on_create(options)


##############################################################################
# 第八段  主程式 + 參數
##############################################################################

def main(settings):
    #Windows 有開顯示縮放時, 不設定的話字會糊掉
    if sys.platform == "win32":
        try:
            import ctypes
            ctypes.windll.shcore.SetProcessDpiAwareness(1)
        except (AttributeError, OSError):
            pass
    root = TkinterDnD.Tk() if TkinterDnD else tk.Tk()
    PySCFGui(root, settings)
    root.mainloop()


if __name__ == "__main__":
    settings = {
        "python": "",              # 指定執行計算的 python.exe; 空字串 = 自動找 (一般不用改)
        "language": "",            # 介面語言: "en" = 英文, "zh" = 中文, 空字串 = 照 Windows 的語言 (之後用介面上的選單換, 會記在設定檔)
        "output_mode": "same",     # 第一次開啟時的輸出位置: "same" = 和輸入檔同一個資料夾, "custom" = 自己指定
        "output_folder": "",       # 第一次開啟時的自訂輸出資料夾 (之後會記在 pyscf_gui_config.json)
        "start_script": "",        # 開啟時先載入的輸入檔; 空字串 = 不載入
        "input_folder": "",        # Browse 時一開始的資料夾; 空字串 = 上次用的資料夾
        "check_timeout": 120,      # 檢查輸入檔最多花幾秒
        "check_delay_ms": 1500,    # 打字停下來多久之後自動檢查 (毫秒)
        "window_size": "1500x850", # 視窗大小 (寬x高, 像素)
        "font_size": 10,           # 輸入檔和輸出的字體大小
        "refresh_ms": 200,         # 多久更新一次輸出 (毫秒)
    }
    main(settings)
