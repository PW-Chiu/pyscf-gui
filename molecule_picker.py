##########
# 週期表選分子的視窗 (New file 裡的 Pick molecule 按鈕)
#
# 用法:
#   MoleculePicker(父視窗, on_pick)       選好按 Use this molecule 時呼叫 on_pick(分子)
#   分子的格式見 molecule_library.py (name, atoms, charge, spin, source)
#
# 操作:
#   週期表: 左鍵 = 加一個原子, 右鍵 = 減一個原子
#   候選清單: 內建分子庫裡元素種類一樣的分子 (原子數也一樣的標 ★); Search PubChem = 上網查同樣化學式的分子
#   右邊: 3D 預覽, 電荷和 spin (依電子數自動判斷, 可以改)
#
# 另外 PasteCoordinates(父視窗, on_pick): 貼上從 Avogadro 等程式複製的座標 (直角座標或 Z-matrix)
#
# 程式分成五段:
#   第一段  顏色
#   第二段  共用: 電荷和 spin
#   第三段  週期表視窗的版面
#   第四段  選分子、PubChem
#   第五段  貼上座標的視窗
##########
import threading
import tkinter as tk
from tkinter import ttk

import molecule_library as lib
from i18n import tr
from molecule_view import MoleculeView


##############################################################################
# 第一段  顏色
##############################################################################

#週期表上每一類元素的底色
CATEGORY_COLORS = {
    "nonmetal": "#c8f0c8", "halogen": "#f6f0a8", "noble": "#c8e0f8", "alkali": "#f8c8c8",
    "alkaline": "#f8dcc0", "metalloid": "#d8e8c0", "transition": "#e8d8f0", "metal": "#dcdcdc",
    "lanthanide": "#f0d8e8",
}
SELECTED_COLOR = "#1f5fbf"            # 選了的元素: 藍底白字

SPIN_NAMES = {0: "singlet", 1: "doublet", 2: "triplet", 3: "quartet", 4: "quintet", 5: "sextet", 6: "septet"}


#座標來源 (分子資料裡存英文) -> 畫面上顯示的文字
def source_text(source):
    if source.startswith("PubChem CID "):
        cid = source.split()[2]
        return tr("PubChem CID {cid} (3D conformer, optimize first)", cid=cid)
    if source.startswith("Pasted ") and source.endswith(" coordinates"):
        return tr("Pasted {kind} coordinates", kind=tr(source[len("Pasted "):-len(" coordinates")]))
    return tr(source)


##############################################################################
# 第二段  共用: 電荷和 spin (週期表視窗、貼上座標的視窗都用)
##############################################################################

#用的類別要有: self.current (分子或 None), self.use_button
class ChargeSpinMixin:

    #電荷、spin 的輸入框和說明 (放在 parent 裡)
    def build_charge_spin(self, parent):
        state = ttk.Frame(parent)
        state.pack(fill="x", pady=(6, 0))
        ttk.Label(state, text=tr("Charge:")).pack(side="left")
        self.charge = tk.StringVar(value="0")
        self.charge_box = ttk.Spinbox(state, from_=-6, to=6, width=4, textvariable=self.charge,
                                      command=self.charge_changed)
        self.charge_box.pack(side="left", padx=(4, 14))
        self.charge_box.bind("<KeyRelease>", lambda e: self.charge_changed())
        ttk.Label(state, text=tr("Spin (2S):")).pack(side="left")
        self.spin = tk.StringVar(value="0")
        self.spin_box = ttk.Spinbox(state, from_=0, to=10, width=4, textvariable=self.spin,
                                    command=self.update_info)
        self.spin_box.pack(side="left", padx=4)
        self.spin_box.bind("<KeyRelease>", lambda e: self.update_info())
        self.info = ttk.Label(parent, wraplength=340, justify="left")
        self.info.pack(anchor="w", pady=(4, 0))

    #電荷改了: spin 依新的電子數重新判斷
    def charge_changed(self):
        if self.current is None:
            return
        try:
            charge = int(self.charge.get())
        except ValueError:
            self.update_info()
            return
        self.spin.set(str(lib.default_spin(self.current["atoms"], charge)))
        self.update_info()

    #電子數、spin 的說明; 不合理時不能按 Use
    def update_info(self):
        if self.current is None:
            return
        try:
            charge, spin = int(self.charge.get()), int(self.spin.get())
        except ValueError:
            self.info.configure(text=tr("Charge and spin must be whole numbers."), foreground="#c0392b")
            self.use_button.configure(state="disabled")
            return
        n = lib.electrons(self.current["atoms"], charge)
        if n < 1 or spin < 0 or spin > n or (n - spin) % 2:
            self.info.configure(text=tr("{n} electrons cannot have spin = {spin}. Use {a}, {b}, ...",
                                        n=n, spin=spin, a=n % 2, b=n % 2 + 2), foreground="#c0392b")
            self.use_button.configure(state="disabled")
            return
        state = tr(SPIN_NAMES[spin]) if spin in SPIN_NAMES else f"{spin + 1}-plet"
        text = tr("{n} electrons, spin = {spin} ({state}, {spin} unpaired).", n=n, spin=spin, state=state)
        if spin:
            text += tr("  Open shell: the reference will be set to Unrestricted.")
        if "Built-in" not in self.current["source"] and len(self.current["atoms"]) > 1:
            text += tr("\nSpin is guessed from the number of electrons (lowest possible). Check it if unsure.")
        self.info.configure(text=text, foreground="#1f5fbf")
        self.use_button.configure(state="normal")


##############################################################################
# 第三段  週期表視窗的版面
##############################################################################

class MoleculePicker(ChargeSpinMixin, tk.Toplevel):

    def __init__(self, parent, on_pick):
        super().__init__(parent)
        self.on_pick = on_pick
        self.title(tr("Pick a molecule"))
        self.transient(parent)
        self.counts = {}                 # 選的元素 -> 原子數
        self.items = {}                  # 候選清單的列 id -> 分子 (PubChem 的還沒下載時 atoms = None)
        self.pubchem_atoms = {}          # 已經下載的 PubChem 結構 (cid -> atoms), 不用重複下載
        self.current = None              # 現在選的分子
        self.search_id = 0               # 每查一次 PubChem +1, 舊的結果回來時不用

        body = ttk.Frame(self, padding=10)
        body.pack(fill="both", expand=True)

        #週期表
        ttk.Label(body, text=tr("Click an element to add one atom, right-click to remove one.  "
                                "Molecules made of the chosen elements are listed below."),
                  foreground="#444444").pack(anchor="w")
        table = ttk.Frame(body)
        table.pack(anchor="w", pady=(6, 0))
        self.element_buttons = {}
        for e in lib.ELEMENTS:
            row, col = e["position"]
            button = tk.Button(table, text=e["symbol"], width=3, relief="groove", bd=1,
                               font=("Segoe UI", 9), bg=CATEGORY_COLORS[e["category"]],
                               command=lambda s=e["symbol"]: self.change(s, +1))
            button.bind("<Button-3>", lambda event, s=e["symbol"]: self.change(s, -1))
            button.grid(row=row + (1 if row == 7 else 0), column=col, padx=1, pady=1)
            button.tooltip = f"{e['symbol']}  {e['name']}  (Z = {e['z']})"
            button.bind("<Enter>", lambda event, b=button: self.hint.set(b.tooltip))
            self.element_buttons[e["symbol"]] = button
        ttk.Label(table, text="").grid(row=6, column=0, pady=2)                # 鑭系上面空一點
        ttk.Label(table, text="La–Lu", foreground="#666666").grid(row=8, column=0, columnspan=2)

        #選了什麼
        chosen = ttk.Frame(body)
        chosen.pack(fill="x", pady=(8, 4))
        self.formula_var = tk.StringVar()
        ttk.Label(chosen, textvariable=self.formula_var, font=("Segoe UI", 13, "bold")).pack(side="left")
        ttk.Button(chosen, text=tr("Clear"), command=self.clear).pack(side="left", padx=(12, 0))
        self.hint = tk.StringVar()
        ttk.Label(chosen, textvariable=self.hint, foreground="#666666").pack(side="right")

        #下半部: 左邊候選清單, 右邊 3D 預覽
        lower = ttk.Frame(body)
        lower.pack(fill="both", expand=True)
        left = ttk.Frame(lower)
        left.pack(side="left", fill="both", expand=True)
        columns = ("formula", "charge", "spin", "source")
        self.tree = ttk.Treeview(left, columns=columns, height=12, selectmode="browse")
        self.tree.heading("#0", text=tr("Molecule"))
        self.tree.column("#0", width=230)
        for col, text, width in [("formula", "Formula", 80), ("charge", "Charge", 55),
                                 ("spin", "Spin", 45), ("source", "Geometry from", 260)]:
            self.tree.heading(col, text=tr(text))
            self.tree.column(col, width=width, anchor="w")
        scroll = ttk.Scrollbar(left, orient="vertical", command=self.tree.yview)
        self.tree.configure(yscrollcommand=scroll.set)
        self.tree.bind("<<TreeviewSelect>>", lambda e: self.select())
        self.tree.bind("<Double-1>", lambda e: self.use())
        search = ttk.Frame(left)
        search.pack(side="bottom", fill="x", pady=(6, 0))
        self.search_button = ttk.Button(search, text=tr("Search PubChem (internet)"), command=self.search_pubchem)
        self.search_button.pack(side="left")
        self.status = tk.StringVar()
        ttk.Label(search, textvariable=self.status, foreground="#1f5fbf").pack(side="left", padx=8)
        scroll.pack(side="right", fill="y")
        self.tree.pack(side="left", fill="both", expand=True)

        right = ttk.Frame(lower)
        right.pack(side="left", fill="y", padx=(10, 0))
        self.view = MoleculeView(right)
        self.view.canvas.get_tk_widget().configure(width=340, height=300)
        self.view.frame.pack(fill="both", expand=True)

        self.build_charge_spin(right)                     # 電荷和 spin

        bottom = ttk.Frame(body)
        bottom.pack(fill="x", pady=(10, 0))
        ttk.Button(bottom, text=tr("Cancel"), command=self.destroy).pack(side="right")
        self.use_button = ttk.Button(bottom, text=tr("Use this molecule"), command=self.use)
        self.use_button.pack(side="right", padx=4)

        self.refresh()
        self.grab_set()

    ##########################################################################
    # 第四段  選分子、PubChem
    ##########################################################################

    #週期表按一下: 原子數 +1 / -1
    def change(self, symbol, step):
        n = self.counts.get(symbol, 0) + step
        if n > 0:
            self.counts[symbol] = n
        else:
            self.counts.pop(symbol, None)
        self.refresh()

    def clear(self):
        self.counts = {}
        self.refresh()

    #重新列出候選分子
    def refresh(self):
        for symbol, button in self.element_buttons.items():
            chosen = symbol in self.counts
            e = lib.ELEMENTS[lib.Z[symbol] - 1]
            button.configure(bg=SELECTED_COLOR if chosen else CATEGORY_COLORS[e["category"]],
                             fg="white" if chosen else "black")
        if self.counts:
            n = sum(lib.Z[s] * c for s, c in self.counts.items())
            self.formula_var.set(tr("{formula}    ({n} electrons when neutral)", formula=lib.formula(self.counts), n=n))
        else:
            self.formula_var.set(tr("Nothing chosen yet (all built-in molecules are listed)"))
        self.search_id += 1                                   # 還在查的 PubChem 結果不要了
        self.status.set("")
        self.search_button.configure(state="normal" if self.counts else "disabled")

        self.tree.delete(*self.tree.get_children())
        self.items = {}
        found = lib.candidates(self.counts)
        for mol, exact in found:
            self.add_row(mol, exact)
        if not found:
            self.status.set(tr("Not in the built-in list. Try Search PubChem."))
        children = self.tree.get_children()
        if children:
            self.tree.selection_set(children[0])
        else:
            self.show(None)

    def add_row(self, mol, exact):
        comp = lib.formula(lib.composition(mol["atoms"])) if mol["atoms"] else mol["formula"]
        spin = mol["spin"] if mol["atoms"] else "?"
        name = ("★ " if exact else "    ") + mol["name"]
        row = self.tree.insert("", "end", text=name, values=(comp, f"{mol['charge']:+d}" if mol["charge"] else "0",
                                                             spin, source_text(mol["source"])))
        self.items[row] = mol
        return row

    #清單選了一列: PubChem 的還沒有座標時先下載
    def select(self):
        selection = self.tree.selection()
        if not selection:
            return
        mol = self.items[selection[0]]
        if mol["atoms"] is None:
            cid = mol["cid"]
            if cid in self.pubchem_atoms:
                self.pubchem_loaded(selection[0], self.pubchem_atoms[cid])
                return
            self.show(None, tr("Downloading the 3D structure from PubChem ..."))
            self.run_in_background(lambda: lib.pubchem_atoms(cid),
                                   lambda atoms, row=selection[0]: self.pubchem_loaded(row, atoms),
                                   tr("PubChem download failed"))
            return
        self.show(mol)

    #PubChem 的座標下載好了: 補上 spin, 更新那一列
    def pubchem_loaded(self, row, atoms):
        mol = self.items.get(row)
        if mol is None:                                       # 清單已經換了
            return
        self.pubchem_atoms[mol["cid"]] = atoms
        if atoms is None:
            self.show(None, tr("PubChem has no 3D structure for this compound (often a salt or a mixture)."))
            return
        mol["atoms"] = atoms
        mol["spin"] = lib.default_spin(atoms, mol["charge"])
        self.tree.set(row, "spin", mol["spin"])
        if self.tree.selection() and self.tree.selection()[0] == row:
            self.show(mol)

    #在背景做 (不讓視窗卡住); 做完在主執行緒呼叫 done(結果)
    def run_in_background(self, work, done, error_text):
        result = {}

        def worker():
            try:
                result["value"] = work()
            except Exception as error:                        # 網路斷線、逾時等
                result["error"] = error

        thread = threading.Thread(target=worker, daemon=True)
        thread.start()

        def poll():
            if not self.winfo_exists():
                return
            if thread.is_alive():
                self.after(100, poll)
            elif "error" in result:
                self.status.set("")
                self.search_button.configure(state="normal" if self.counts else "disabled")
                self.show(None, f"{error_text}: {result['error']}")
            else:
                done(result["value"])
        self.after(100, poll)

    #用化學式到 PubChem 查; 結果加在清單後面
    def search_pubchem(self):
        if not self.counts:
            return
        self.search_id += 1
        my_id = self.search_id
        counts = dict(self.counts)
        self.status.set(tr("Searching PubChem for {formula} ...", formula=lib.formula(counts)))
        self.search_button.configure(state="disabled")

        def done(rows):
            if my_id != self.search_id:                       # 中途改了元素, 這個結果不要了
                return
            self.search_button.configure(state="normal")
            for r in rows:
                mol = {"name": r["name"], "formula": r["formula"], "atoms": None, "charge": r["charge"],
                       "spin": 0, "source": f"PubChem CID {r['cid']} (3D conformer, optimize first)",
                       "cid": r["cid"]}
                self.add_row(mol, False)
            self.status.set(tr("PubChem: {n} found", n=len(rows)) if rows else
                            tr("PubChem has nothing with the formula {formula}.", formula=lib.formula(counts)))

        self.run_in_background(lambda: lib.pubchem_search(counts), done,
                               tr("PubChem search failed (check the internet)"))

    #右邊顯示選的分子; mol = None 時顯示 message
    def show(self, mol, message=""):
        self.current = mol
        if mol is None:
            self.view.clear(message or tr("No molecule"))
            self.info.configure(text=message, foreground="#c0392b")
            self.use_button.configure(state="disabled")
            return
        title = f"{mol['name']}  ({lib.formula(lib.composition(mol['atoms']))})"
        self.view.show([list(a) for a in mol["atoms"]], title=title)
        self.charge.set(str(mol["charge"]))
        self.spin.set(str(mol["spin"]))
        self.update_info()

    def use(self):
        if self.current is None or str(self.use_button["state"]) == "disabled":
            return
        mol = {"name": self.current["name"], "atoms": [list(a) for a in self.current["atoms"]],
               "charge": int(self.charge.get()), "spin": int(self.spin.get()),
               "source": self.current["source"]}
        self.destroy()
        self.on_pick(mol)


##############################################################################
# 第五段  貼上座標的視窗
##############################################################################

class PasteCoordinates(ChargeSpinMixin, tk.Toplevel):

    def __init__(self, parent, on_pick):
        super().__init__(parent)
        self.on_pick = on_pick
        self.title(tr("Paste coordinates"))
        self.transient(parent)
        self.current = None              # 讀得懂時 = 分子, 讀不懂時 = None
        self.kind = ""                   # "Cartesian" 或 "Z-matrix"
        self.pending = None              # 打字停下來之後才讀 (after 的 id)

        body = ttk.Frame(self, padding=10)
        body.pack(fill="both", expand=True)
        ttk.Label(body, justify="left", foreground="#444444", text=tr(
            "Paste the coordinates of one molecule here (Ctrl+V), for example copied from Avogadro.\n"
            "  Cartesian:  one atom per line, element x y z   (xyz files, GAMESS, MOPAC, Turbomole also work)\n"
            "  Z-matrix:   O  /  H 1 0.96  /  H 1 0.96 2 104.5  /  ...   "
            "(variables such as  R1 = 0.96  may follow the atoms)")).pack(anchor="w")

        lower = ttk.Frame(body)
        lower.pack(fill="both", expand=True, pady=(8, 0))
        left = ttk.Frame(lower)
        left.pack(side="left", fill="both", expand=True)

        #輸入框
        box = ttk.Frame(left)
        box.pack(fill="both", expand=True)
        self.text = tk.Text(box, width=62, height=20, font=("Consolas", 10), wrap="none", undo=True)
        scroll = ttk.Scrollbar(box, orient="vertical", command=self.text.yview)
        self.text.configure(yscrollcommand=scroll.set)
        scroll.pack(side="right", fill="y")
        self.text.pack(side="left", fill="both", expand=True)
        self.text.bind("<<Modified>>", self.on_edit)

        #按鈕、單位、名稱
        tools = ttk.Frame(left)
        tools.pack(fill="x", pady=(6, 0))
        ttk.Button(tools, text=tr("Paste from clipboard"), command=self.paste).pack(side="left")
        ttk.Button(tools, text=tr("Clear"), command=lambda: self.text.delete("1.0", "end")).pack(side="left", padx=4)
        ttk.Label(tools, text=tr("   Unit:")).pack(side="left")
        self.unit = tk.StringVar(value="Angstrom")
        for value, text in [("Angstrom", "Å"), ("Bohr", "Bohr")]:
            ttk.Radiobutton(tools, text=text, value=value, variable=self.unit,
                            command=self.parse).pack(side="left", padx=(4, 0))
        names = ttk.Frame(left)
        names.pack(fill="x", pady=(6, 0))
        ttk.Label(names, text=tr("Name:")).pack(side="left")
        self.name = tk.StringVar()
        ttk.Entry(names, textvariable=self.name, width=30).pack(side="left", padx=4)
        ttk.Label(names, text=tr("(empty = the formula)"), foreground="#666666").pack(side="left")
        self.status = ttk.Label(left, wraplength=520, justify="left")
        self.status.pack(anchor="w", pady=(6, 0))

        #右邊: 3D 預覽 + 電荷和 spin
        right = ttk.Frame(lower)
        right.pack(side="left", fill="y", padx=(10, 0))
        self.view = MoleculeView(right)
        self.view.canvas.get_tk_widget().configure(width=340, height=300)
        self.view.frame.pack(fill="both", expand=True)
        self.build_charge_spin(right)

        bottom = ttk.Frame(body)
        bottom.pack(fill="x", pady=(10, 0))
        ttk.Button(bottom, text=tr("Cancel"), command=self.destroy).pack(side="right")
        self.use_button = ttk.Button(bottom, text=tr("Use this molecule"), command=self.use)
        self.use_button.pack(side="right", padx=4)

        self.parse()
        self.grab_set()
        self.text.focus_set()

    #剪貼簿的文字放進輸入框 (取代原本的內容)
    def paste(self):
        try:
            text = self.clipboard_get()
        except tk.TclError:
            text = ""
        self.text.delete("1.0", "end")
        self.text.insert("1.0", text)

    #打字 / 貼上之後, 停 0.3 秒再讀
    def on_edit(self, event=None):
        self.text.edit_modified(False)
        if self.pending:
            self.after_cancel(self.pending)
        self.pending = self.after(300, self.parse)

    #讀輸入框的座標, 更新 3D 預覽和說明
    def parse(self):
        self.pending = None
        text = self.text.get("1.0", "end")
        try:
            result = lib.parse_coordinates(text, self.unit.get())
        except ValueError as error:
            self.current = None
            empty = not text.strip()
            self.view.clear(tr("Paste coordinates on the left") if empty else tr("Cannot read the coordinates"))
            self.status.configure(text="" if empty else str(error), foreground="#c0392b")
            self.info.configure(text="")
            self.use_button.configure(state="disabled")
            return
        atoms = result["atoms"]
        self.kind = result["kind"]
        try:
            charge = int(self.charge.get())
        except ValueError:
            charge = 0
        formula = lib.formula(lib.composition(atoms))
        self.current = {"name": formula, "atoms": atoms, "charge": charge,
                        "spin": lib.default_spin(atoms, charge),
                        "source": f"Pasted {self.kind} coordinates"}
        text = tr("Read as {kind}: {n} atoms, {formula}.", kind=tr(self.kind), n=len(atoms), formula=formula)
        if result["notes"]:
            text += "  " + "  ".join(result["notes"])
        self.status.configure(text=text, foreground="#1f7a1f" if not result["notes"] else "#b07000")
        self.view.show([list(a) for a in atoms], title=formula)
        self.spin.set(str(self.current["spin"]))
        self.update_info()

    def use(self):
        if self.current is None or str(self.use_button["state"]) == "disabled":
            return
        mol = {"name": self.name.get().strip() or self.current["name"],
               "atoms": [list(a) for a in self.current["atoms"]],
               "charge": int(self.charge.get()), "spin": int(self.spin.get()),
               "source": self.current["source"]}
        self.destroy()
        self.on_pick(mol)
