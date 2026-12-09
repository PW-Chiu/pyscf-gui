##########
# 3D 分子預覽 (黑色背景的球棍模型, 滑鼠拖曳可以旋轉)
#
# 用法:
#   view = MoleculeView(父元件)
#   view.frame.pack(...)
#   view.show([["O", 0, 0, 0], ["H", 0.75, 0.59, 0], ...], title="H2O")   # 座標單位 Å
#   view.clear("No structure")
#
# 程式分成三段:
#   第一段  元素的顏色和半徑
#   第二段  找出化學鍵
#   第三段  畫圖的元件 (matplotlib 3D 放進 tkinter)
##########
import tkinter as tk
from tkinter import ttk

import numpy as np
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg

from i18n import language, tr


##############################################################################
# 第一段  元素的顏色和半徑
##############################################################################

#CPK 配色 (常見的分子模型顏色); 沒有列出的元素用粉紅色
COLORS = {
    "H": "#ffffff", "He": "#d9ffff", "Li": "#cc80ff", "Be": "#c2ff00", "B": "#ffb5b5",
    "C": "#909090", "N": "#3050f8", "O": "#ff0d0d", "F": "#90e050", "Ne": "#b3e3f5",
    "Na": "#ab5cf2", "Mg": "#8aff00", "Al": "#bfa6a6", "Si": "#f0c8a0", "P": "#ff8000",
    "S": "#ffff30", "Cl": "#1ff01f", "Ar": "#80d1e3", "K": "#8f40d4", "Ca": "#3dff00",
    "Ti": "#bfc2c7", "Fe": "#e06633", "Co": "#f090a0", "Ni": "#50d050", "Cu": "#c88033",
    "Zn": "#7d80b0", "Br": "#a62929", "I": "#940094",
}
DEFAULT_COLOR = "#ff1493"

#共價半徑 (Å), 用來判斷兩個原子之間有沒有鍵; 沒有列出的元素用 1.5
COVALENT_RADII = {
    "H": 0.31, "He": 0.28, "Li": 1.28, "Be": 0.96, "B": 0.84, "C": 0.76, "N": 0.71,
    "O": 0.66, "F": 0.64, "Ne": 0.58, "Na": 1.66, "Mg": 1.41, "Al": 1.21, "Si": 1.11,
    "P": 1.07, "S": 1.05, "Cl": 1.02, "Ar": 1.06, "K": 2.03, "Ca": 1.76, "Ti": 1.60,
    "Fe": 1.32, "Co": 1.26, "Ni": 1.24, "Cu": 1.32, "Zn": 1.22, "Br": 1.20, "I": 1.39,
}
DEFAULT_RADIUS = 1.5

#共價半徑和的幾倍以內算有鍵
BOND_FACTOR = 1.2


def element(symbol):
    #PySCF 的符號可能帶編號或幽靈原子標記 (例如 "H1", "GHOST-O"), 只取元素的部分
    letters = "".join(ch for ch in symbol.split("-")[-1] if ch.isalpha())
    return letters[:1].upper() + letters[1:2].lower() if letters else "X"


##############################################################################
# 第二段  找出化學鍵
##############################################################################

#兩原子距離 < BOND_FACTOR * (兩個共價半徑相加) 就算有鍵; 回傳 [(i, j), ...]
def find_bonds(symbols, coords):
    radii = np.array([COVALENT_RADII.get(s, DEFAULT_RADIUS) for s in symbols])
    bonds = []
    for i in range(len(symbols)):
        for j in range(i + 1, len(symbols)):
            if np.linalg.norm(coords[i] - coords[j]) < BOND_FACTOR * (radii[i] + radii[j]):
                bonds.append((i, j))
    return bonds


##############################################################################
# 第三段  畫圖的元件
##############################################################################

class MoleculeView:

    def __init__(self, parent, background="black"):
        self.background = background
        self.frame = ttk.Frame(parent)

        bar = ttk.Frame(self.frame)
        bar.pack(fill="x")
        self.title_var = tk.StringVar(value=tr("3D preview"))
        ttk.Label(bar, textvariable=self.title_var).pack(side="left")
        self.reset_button = ttk.Button(bar, text=tr("Reset view"), command=self.reset_view)
        self.reset_button.pack(side="right")
        self.labels_var = tk.BooleanVar(value=True)
        self.labels_button = ttk.Checkbutton(bar, text=tr("Labels"), variable=self.labels_var, command=self.redraw)
        self.labels_button.pack(side="right", padx=6)

        self.figure = Figure(figsize=(4, 4), facecolor=background)
        self.axes = self.figure.add_subplot(111, projection="3d")
        self.figure.subplots_adjust(0, 0, 1, 1)
        self.canvas = FigureCanvasTkAgg(self.figure, master=self.frame)
        self.canvas.get_tk_widget().configure(width=560, height=560)     # 一開始的大小 (之後跟著視窗變)
        self.canvas.get_tk_widget().pack(fill="both", expand=True)
        self.drag_label = ttk.Label(self.frame, text=tr("Drag to rotate"), foreground="#888888")
        self.drag_label.pack(anchor="e")

        self.atoms = None
        self.fixed_half = None                        # 動畫時固定畫面範圍 (None = 每個結構自己決定)
        self.clear(tr("No structure yet"))

    #換語言: 按鈕的文字重設 (畫面上的分子不動)
    def retranslate(self):
        self.reset_button.configure(text=tr("Reset view"))
        self.labels_button.configure(text=tr("Labels"))
        self.drag_label.configure(text=tr("Drag to rotate"))
        if self.atoms is None:
            self.title_var.set(tr("3D preview"))
            self.clear(tr("No structure yet"))

    #軸、格線、背景都藏起來, 只留分子
    def _prepare_axes(self):
        ax = self.axes
        ax.clear()
        ax.set_facecolor(self.background)
        ax.set_axis_off()
        return ax

    def clear(self, message=""):
        self.atoms = None
        ax = self._prepare_axes()
        #中文要用有中文字的字型 (matplotlib 預設的字型沒有中文)
        font = {"fontfamily": "Microsoft JhengHei"} if language() == "zh" else {}
        ax.text2D(0.5, 0.5, message, color="#aaaaaa", ha="center", va="center",
                  transform=ax.transAxes, **font)
        self.canvas.draw_idle()

    #atoms: [[元素, x, y, z], ...] (Å)
    def show(self, atoms, title=""):
        keep_view = self.atoms is not None              # 換結構時保留現在的旋轉角度
        self.atoms = atoms
        self.title_var.set(title or tr("3D preview"))
        self.redraw(keep_view=keep_view)

    def reset_view(self):
        self.axes.view_init(elev=20, azim=-60)
        self.canvas.draw_idle()

    def redraw(self, keep_view=True):
        if self.atoms is None:
            return
        elev, azim = self.axes.elev, self.axes.azim
        ax = self._prepare_axes()
        draw_molecule(ax, self.atoms, labels=self.labels_var.get(), half=self.fixed_half)
        if keep_view:
            ax.view_init(elev=elev, azim=azim)
        else:
            ax.view_init(elev=20, azim=-60)
        self.canvas.draw_idle()


#把分子畫在一個 3D 軸上 (預覽和存動畫都用它)
#half: 座標範圍 (±half Å); None = 照這個分子的大小. 動畫時用同一個值, 畫面才不會一直縮放
def draw_molecule(ax, atoms, labels=True, half=None):
    symbols = [element(a[0]) for a in atoms]
    coords = np.array([a[1:4] for a in atoms], dtype=float)
    coords = coords - coords.mean(axis=0)

    #化學鍵: 每一根鍵分成兩半, 各用兩端原子的顏色
    for i, j in find_bonds(symbols, coords):
        mid = (coords[i] + coords[j]) / 2
        for k, end in [(i, coords[i]), (j, coords[j])]:
            ax.plot(*zip(end, mid), color=COLORS.get(symbols[k], DEFAULT_COLOR),
                    linewidth=7, solid_capstyle="round")

    #原子: 大小跟共價半徑成正比
    radii = np.array([COVALENT_RADII.get(s, DEFAULT_RADIUS) for s in symbols])
    colors = [COLORS.get(s, DEFAULT_COLOR) for s in symbols]
    ax.scatter(coords[:, 0], coords[:, 1], coords[:, 2], s=(radii * 70) ** 2 / 2,
               c=colors, edgecolors="#333333", linewidths=0.5, depthshade=False, alpha=1.0)
    if labels:
        for n, (s, xyz) in enumerate(zip(symbols, coords), start=1):
            ax.text(*xyz, f"  {s}{n}", color="#dddddd", fontsize=9)

    #三個方向用同樣的比例 (不然分子會變形)
    if half is None:
        half = molecule_size(atoms)
    ax.set_xlim(-half, half)
    ax.set_ylim(-half, half)
    ax.set_zlim(-half, half)
    try:
        ax.set_box_aspect((1, 1, 1))
    except AttributeError:
        pass
    ax.dist = 6.5                                     # 相機拉近一點 (預設 10, 分子會太小)


#畫面要多大才放得下這個分子 (Å)
def molecule_size(atoms):
    coords = np.array([a[1:4] for a in atoms], dtype=float)
    return max(np.abs(coords - coords.mean(axis=0)).max(), 0.8) + 0.3
