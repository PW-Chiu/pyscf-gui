##########
# 結果圖: 能量曲線 + 對應的結構 (可以播放動畫)
#
#   結構最佳化: 讀 輸入檔名_opt.xyz   (每一步的結構和能量)
#               能量 vs 步數, 播放 = 從起始結構一步一步變到最後的結構
#   掃描:       讀 輸入檔名_scan.csv (每一點的變數值和能量) + 輸入檔名_scan.xyz (每一點的結構)
#               1 個變數在變: 能量曲線;  2 個變數在變: 等高線圖 (位能面);  3 個以上: 能量 vs 點的編號
#
#   點曲線上的點 = 看那一點的結構;  播放 / 拖曳滑桿 = 動畫
#   計算還在跑的時候, 檔案一有新的點就自動更新
#   可以存成 PNG (能量圖) 和 GIF (動畫: 能量圖 + 結構)
#
# 用法:
#   open_results(父視窗, 輸出資料夾, 輸入檔名(不含副檔名))
#
# 程式分成三段:
#   第一段  讀檔
#   第二段  結果圖的視窗
#   第三段  打開視窗 (給主程式用)
##########
import re
import tkinter as tk
from pathlib import Path
from tkinter import filedialog, messagebox, ttk

import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.figure import Figure

from i18n import language, tr
from molecule_view import MoleculeView, draw_molecule, molecule_size


##############################################################################
# 第一段  讀檔
##############################################################################

HARTREE_TO = {"kcal/mol": 627.509474, "cm-1": 219474.6313632, "eV": 27.211386246}
ENERGY_IN_COMMENT = re.compile(r"E = (-?\d+\.\d+)")
GRAD_IN_COMMENT = re.compile(r"\|grad\| = (\d+\.\d+)")


#多個結構的 xyz 檔 -> [(註解行, [[元素, x, y, z], ...]), ...]; 最後一個結構寫到一半 (還在算) 的話不要
def read_xyz_frames(path):
    frames = []
    lines = Path(path).read_text(encoding="utf-8", errors="replace").splitlines()
    i = 0
    while i < len(lines):
        try:
            n = int(lines[i].strip())
        except ValueError:
            break
        block = lines[i + 2:i + 2 + n]
        if len(block) < n:
            break
        try:
            atoms = [[p.split()[0]] + [float(v) for v in p.split()[1:4]] for p in block]
        except (ValueError, IndexError):
            break
        frames.append((lines[i + 1], atoms))
        i += 2 + n
    return frames


#結構最佳化: 每一步 = 一個點
def load_optimization(xyz_path):
    frames = read_xyz_frames(xyz_path)
    energies, grads = [], []
    for comment, _ in frames:
        found = ENERGY_IN_COMMENT.search(comment)
        energies.append(float(found.group(1)) if found else float("nan"))
        found = GRAD_IN_COMMENT.search(comment)
        grads.append(float(found.group(1)) if found else None)
    return {"kind": "opt", "names": [], "values": [(n,) for n in range(1, len(frames) + 1)],
            "energies": np.array(energies), "converged": [True] * len(frames),
            "grads": grads, "frames": [atoms for _, atoms in frames], "files": [Path(xyz_path)]}


#掃描: csv 的第一行是欄位名稱 ("# R1, R2, THETA, E (Hartree), converged"); E 前面的欄位是掃描變數
def load_scan(csv_path, xyz_path):
    names, rows = [], []
    for line in Path(csv_path).read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith("#"):
            names = [c.strip() for c in line[1:].split(",")]
            continue
        cells = [c.strip() for c in line.split(",")]
        if names and len(cells) == len(names):
            try:
                rows.append([float(c) for c in cells])
            except ValueError:
                pass
    if not names or "E (Hartree)" not in names:
        raise ValueError(tr("{file} is not a scan table made by this app.", file=Path(csv_path).name))
    first_energy = min(i for i, c in enumerate(names) if c.startswith("E"))
    e_col = names.index("E (Hartree)")
    conv_col = names.index("converged") if "converged" in names else None
    frames = []
    if Path(xyz_path).exists():
        frames = [atoms for _, atoms in read_xyz_frames(xyz_path)]
    return {"kind": "scan", "names": names[:first_energy],
            "values": [tuple(r[:first_energy]) for r in rows],
            "energies": np.array([r[e_col] for r in rows]),
            "converged": [conv_col is None or r[conv_col] == 1 for r in rows],
            "grads": [None] * len(rows),
            "frames": frames[:len(rows)] + [None] * (len(rows) - len(frames)),
            "files": [Path(csv_path), Path(xyz_path)]}


##############################################################################
# 第二段  結果圖的視窗
##############################################################################

class ResultViewer(tk.Toplevel):

    UNITS = ["ΔE (kcal/mol)", "ΔE (cm-1)", "ΔE (eV)", "E (Hartree)"]
    SPEEDS = {"Slow": 1000, "Normal": 400, "Fast": 120}       # 動畫每一格幾毫秒

    def __init__(self, parent, load, title):
        super().__init__(parent)
        self.load = load                                  # 重新讀檔的函數 (自動更新用)
        self.title(title)
        self.geometry("1250x700")
        self.font = {"fontfamily": "Microsoft JhengHei"} if language() == "zh" else {}
        self.data = None
        self.index = 0
        self.playing = False
        self.mtimes = None

        #上面: 說明 + 能量單位
        top = ttk.Frame(self, padding=(8, 6))
        top.pack(fill="x")
        self.summary = ttk.Label(top, foreground="#1f5fbf")
        self.summary.pack(side="left")
        self.unit = ttk.Combobox(top, state="readonly", width=14, values=self.UNITS)
        self.unit.set(self.UNITS[0])
        self.unit.bind("<<ComboboxSelected>>", lambda e: self.draw_plot())
        self.unit.pack(side="right")
        ttk.Label(top, text=tr("Energy:")).pack(side="right", padx=4)

        #下面: 播放的按鈕、滑桿、這一點的資訊
        self.info = ttk.Label(self, padding=(8, 0, 8, 8), font=("Consolas", 10))
        self.info.pack(side="bottom", fill="x")
        bottom = ttk.Frame(self, padding=8)
        bottom.pack(side="bottom", fill="x")
        ttk.Button(bottom, text="|◀", width=4, command=lambda: self.go(0)).pack(side="left")
        ttk.Button(bottom, text="◀", width=4, command=lambda: self.go(self.index - 1)).pack(side="left", padx=2)
        self.play_button = ttk.Button(bottom, text=tr("Play"), width=8, command=self.toggle_play)
        self.play_button.pack(side="left")
        ttk.Button(bottom, text="▶", width=4, command=lambda: self.go(self.index + 1)).pack(side="left", padx=2)
        ttk.Button(bottom, text="▶|", width=4, command=lambda: self.go(len(self.data["energies"]) - 1)).pack(side="left")
        self.speed = ttk.Combobox(bottom, state="readonly", width=8,
                                  values=[tr(k) for k in self.SPEEDS])
        self.speed.set(tr("Normal"))
        self.speed.pack(side="left", padx=(10, 0))
        self.loop = tk.BooleanVar(value=True)
        ttk.Checkbutton(bottom, text=tr("Loop"), variable=self.loop).pack(side="left", padx=6)
        self.slider = ttk.Scale(bottom, from_=0, to=1, orient="horizontal",
                                command=lambda v: self.go(int(round(float(v))), from_slider=True))
        self.slider.pack(side="left", fill="x", expand=True, padx=8)
        ttk.Button(bottom, text=tr("Save animation (GIF)..."), command=self.save_gif).pack(side="right")
        ttk.Button(bottom, text=tr("Save plot (PNG)..."), command=self.save_png).pack(side="right", padx=4)


        #中間: 左邊能量圖, 右邊結構
        middle = ttk.PanedWindow(self, orient="horizontal")
        middle.pack(fill="both", expand=True, padx=8)
        left = ttk.Frame(middle)
        self.figure = Figure(figsize=(6, 4.5))
        self.axes = self.figure.add_subplot(111)
        self.canvas = FigureCanvasTkAgg(self.figure, master=left)
        self.canvas.get_tk_widget().configure(width=600, height=420)
        self.canvas.get_tk_widget().pack(fill="both", expand=True)
        self.canvas.mpl_connect("button_press_event", self.clicked)
        ttk.Label(left, text=tr("Click a point to see its structure."), foreground="#888888").pack(anchor="w")
        middle.add(left, weight=3)
        self.view = MoleculeView(middle)
        self.view.canvas.get_tk_widget().configure(width=420, height=420)
        middle.add(self.view.frame, weight=2)

        self.reload(first=True)
        self.protocol("WM_DELETE_WINDOW", self.close)
        self.after(2000, self.watch)

    #讀檔; first = 第一次打開 (停在最後一點 = 最佳化的結果 / 掃描的最後一點)
    def reload(self, first=False):
        at_end = self.data is None or self.index >= len(self.data["energies"]) - 1
        self.data = self.load()
        self.mtimes = self.file_times()
        n = len(self.data["energies"])
        #動畫的畫面範圍: 所有結構裡最大的那個 (畫面才不會一直縮放)
        sizes = [molecule_size(f) for f in self.data["frames"] if f]
        self.view.fixed_half = max(sizes) if sizes else None
        self.slider.configure(to=max(n - 1, 1))
        self.describe()
        if first or at_end:
            self.index = max(n - 1, 0)
        self.draw_plot()
        self.go(self.index)

    def file_times(self):
        return [f.stat().st_mtime if f.exists() else None for f in self.data["files"]]

    #計算還在跑: 檔案有變就重新讀
    def watch(self):
        if not self.winfo_exists():
            return
        try:
            if self.file_times() != self.mtimes:
                self.reload()
        except (OSError, ValueError):
            pass
        self.after(2000, self.watch)

    #哪些變數真的有在變 (點數 > 1)
    def varying(self):
        d = self.data
        return [k for k, name in enumerate(d["names"]) if len({v[k] for v in d["values"]}) > 1]

    def describe(self):
        d = self.data
        n = len(d["energies"])
        if d["kind"] == "opt":
            text = tr("Geometry optimization: {n} steps", n=n)
            if n > 1:
                drop = (d["energies"][0] - d["energies"][-1]) * HARTREE_TO["kcal/mol"]
                text += tr(",  energy dropped by {de:.4f} kcal/mol", de=drop)
        else:
            names = [d["names"][k] for k in self.varying()] or d["names"][:1]
            text = tr("Scan of {names}: {n} points", names=", ".join(names), n=n)
            bad = d["converged"].count(False)
            if bad:
                text += tr(",  {bad} not converged (×)", bad=bad)
            if any(f is None for f in d["frames"]):
                text += tr(",  some structures missing (old scan without {file})", file="_scan.xyz")
        self.summary.configure(text=text)

    #能量換成選的單位 (ΔE = 相對於最低的點)
    def energy_values(self):
        e = self.data["energies"]
        unit = self.unit.get()
        if unit == "E (Hartree)" or not len(e):
            return e, "E (Hartree)"
        name = unit[unit.index("(") + 1:-1]
        return (e - np.nanmin(e)) * HARTREE_TO[name], unit.replace("cm-1", "cm⁻¹")

    #x 軸: 最佳化 = 步數; 掃描 1 個變數 = 變數值; 3 個以上 = 點的編號
    def x_values(self):
        d = self.data
        if d["kind"] == "opt":
            return np.arange(1, len(d["energies"]) + 1), tr("Optimization step")
        varying = self.varying()
        if len(varying) == 1:
            k = varying[0]
            return np.array([v[k] for v in d["values"]]), d["names"][k]
        return np.arange(1, len(d["energies"]) + 1), tr("Scan point")

    #axes = None: 畫在視窗裡 (整張圖重建, 連色條一起); 存 GIF 時傳入別的軸
    def draw_plot(self, axes=None):
        if axes is None:
            self.figure.clear()
            self.axes = axes = self.figure.add_subplot(111)
        d = self.data
        if not len(d["energies"]):
            axes.text(0.5, 0.5, tr("No points yet"), ha="center", va="center", transform=axes.transAxes, **self.font)
            if axes is self.axes:
                self.canvas.draw_idle()
            return
        y, ylabel = self.energy_values()
        varying = self.varying()
        self.plot_points = None                           # 每一點在圖上的位置 (點擊時找最近的點)
        if d["kind"] == "scan" and len(varying) == 2:
            self.draw_surface(axes, y, ylabel, varying)
        else:
            x, xlabel = self.x_values()
            axes.plot(x, y, "-o", color="#1f5fbf", markersize=4, zorder=2)
            bad = [i for i, ok in enumerate(d["converged"]) if not ok]
            if bad:
                axes.plot(x[bad], y[bad], "x", color="#c0392b", markersize=10, mew=2, zorder=3)
            axes.plot([x[self.index]], [y[self.index]], "o", color="#e67e22", markersize=11,
                      markeredgecolor="black", zorder=4)
            axes.set_xlabel(xlabel, **self.font)
            axes.set_ylabel(ylabel)
            axes.grid(alpha=0.3)
            if d["kind"] == "opt":
                axes.xaxis.get_major_locator().set_params(integer=True)
            self.plot_points = np.column_stack([x, y])
        if axes is self.axes:
            self.figure.tight_layout()
            self.canvas.draw_idle()

    #兩個變數: 等高線圖 (位能面); 點不齊 (例如還在算) 時只畫點, 顏色 = 能量
    def draw_surface(self, axes, y, ylabel, varying):
        d = self.data
        a, b = varying
        xa = np.array([v[a] for v in d["values"]])
        xb = np.array([v[b] for v in d["values"]])
        ua, ub = np.unique(xa), np.unique(xb)
        if len(ua) * len(ub) == len(y) and len(ua) > 1 and len(ub) > 1:
            grid = np.full((len(ub), len(ua)), np.nan)
            for i in range(len(y)):
                grid[np.searchsorted(ub, xb[i]), np.searchsorted(ua, xa[i])] = y[i]
            filled = axes.contourf(ua, ub, grid, levels=20, cmap="viridis")
            axes.contour(ua, ub, grid, levels=20, colors="black", linewidths=0.3)
            colorbar_source = filled
        else:
            colorbar_source = axes.scatter(xa, xb, c=y, cmap="viridis", s=40)
        axes.scatter(xa, xb, s=8, color="white", edgecolors="black", linewidths=0.3, zorder=3)
        bad = [i for i, ok in enumerate(d["converged"]) if not ok]
        if bad:
            axes.plot(xa[bad], xb[bad], "x", color="#c0392b", markersize=10, mew=2, zorder=4)
        axes.plot([xa[self.index]], [xb[self.index]], "o", color="#e67e22", markersize=12,
                  markeredgecolor="black", zorder=5)
        axes.figure.colorbar(colorbar_source, ax=axes).set_label(ylabel)
        axes.set_xlabel(d["names"][a])
        axes.set_ylabel(d["names"][b])
        self.plot_points = np.column_stack([xa, xb])

    #點擊圖上的點 -> 跳到那一點 (用螢幕上的距離找最近的點)
    def clicked(self, event):
        if event.inaxes is not self.axes or self.plot_points is None or not len(self.plot_points):
            return
        screen = self.axes.transData.transform(self.plot_points)
        distance = np.hypot(screen[:, 0] - event.x, screen[:, 1] - event.y)
        self.stop()
        self.go(int(np.argmin(distance)))

    #換到第 i 點: 結構、圖上的標記、下面的資訊
    def go(self, i, from_slider=False):
        n = len(self.data["energies"])
        if not n:
            self.view.clear(tr("No points yet"))
            self.info.configure(text="")
            return
        i = min(max(i, 0), n - 1)
        changed = i != self.index
        self.index = i
        if not from_slider:
            self.slider.set(i)
        d = self.data
        atoms = d["frames"][i]
        if d["kind"] == "opt":
            where = tr("Step {i} / {n}", i=i + 1, n=n)
        else:
            where = tr("Point {i} / {n}", i=i + 1, n=n) + "   " + ",  ".join(
                f"{name} = {v:.4f}" for name, v in zip(d["names"], d["values"][i]))
        if atoms:
            self.view.show(atoms, title=where.split("   ")[0])
        else:
            self.view.clear(tr("No structure saved for this point"))
        e = d["energies"][i]
        de = (e - np.nanmin(d["energies"])) * HARTREE_TO["kcal/mol"]
        text = f"{where}    E = {e:.10f} Hartree    ΔE = {de:.4f} kcal/mol"
        if d["grads"][i] is not None:
            text += f"    |grad| = {d['grads'][i]:.6f}"
        if not d["converged"][i]:
            text += "    " + tr("NOT converged")
        self.info.configure(text=text)
        if changed or not from_slider:
            self.draw_plot()

    #播放動畫
    def toggle_play(self):
        if self.playing:
            self.stop()
            return
        if self.index >= len(self.data["energies"]) - 1:
            self.go(0)                                    # 在最後一點按播放 = 從頭開始
        self.playing = True
        self.play_button.configure(text=tr("Pause"))
        self.after(self.delay(), self.next_frame)

    def delay(self):
        names = {tr(k): v for k, v in self.SPEEDS.items()}
        return names.get(self.speed.get(), 400)

    def next_frame(self):
        if not self.playing or not self.winfo_exists():
            return
        n = len(self.data["energies"])
        if self.index >= n - 1:
            if not self.loop.get():
                self.stop()
                return
            self.go(0)
        else:
            self.go(self.index + 1)
        self.after(self.delay(), self.next_frame)

    def stop(self):
        self.playing = False
        self.play_button.configure(text=tr("Play"))

    def close(self):
        self.playing = False
        self.destroy()

    #存檔: 能量圖 (PNG)
    def save_png(self):
        path = filedialog.asksaveasfilename(parent=self, title=tr("Save plot"), defaultextension=".png",
                                            initialdir=str(self.data["files"][0].parent),
                                            initialfile=self.data["files"][0].stem + "_energy.png",
                                            filetypes=[("PNG", "*.png")])
        if path:
            self.figure.savefig(path, dpi=200)
            messagebox.showinfo("PySCF GUI", tr("Saved {path}", path=path), parent=self)

    #存檔: 動畫 (GIF); 每一格 = 左邊能量圖 (標出這一點) + 右邊結構 (用現在的視角)
    def save_gif(self):
        frames = [i for i, f in enumerate(self.data["frames"]) if f]
        if not frames:
            messagebox.showwarning("PySCF GUI", tr("No structures to animate."), parent=self)
            return
        path = filedialog.asksaveasfilename(parent=self, title=tr("Save animation"), defaultextension=".gif",
                                            initialdir=str(self.data["files"][0].parent),
                                            initialfile=self.data["files"][0].stem + "_animation.gif",
                                            filetypes=[("GIF", "*.gif")])
        if not path:
            return
        from PIL import Image
        self.stop()
        self.configure(cursor="watch")
        self.update()
        keep = self.index
        elev, azim = self.view.axes.elev, self.view.axes.azim
        figure = Figure(figsize=(10, 4.5), dpi=90)
        FigureCanvasAgg(figure)
        images = []
        try:
            for i in frames:
                self.index = i
                figure.clear()
                plot = figure.add_axes([0.08, 0.12, 0.40, 0.78])     # 右邊留位置給色條
                self.draw_plot(axes=plot)
                mol_axes = figure.add_axes([0.58, 0.0, 0.42, 1.0], projection="3d")
                mol_axes.set_facecolor("black")
                mol_axes.set_axis_off()
                draw_molecule(mol_axes, self.data["frames"][i], labels=self.view.labels_var.get(),
                              half=self.view.fixed_half)
                mol_axes.view_init(elev=elev, azim=azim)
                figure.text(0.79, 0.94, self.frame_title(i), color="white", ha="center", **self.font)
                figure.add_artist(_black_box(figure))
                figure.canvas.draw()
                images.append(Image.frombuffer("RGBA", figure.canvas.get_width_height(),
                                               figure.canvas.buffer_rgba(), "raw", "RGBA", 0, 1).convert("RGB"))
            images[0].save(path, save_all=True, append_images=images[1:], duration=self.delay(), loop=0)
        finally:
            self.index = keep
            self.configure(cursor="")
            self.draw_plot()
        messagebox.showinfo("PySCF GUI", tr("Saved {path}", path=path), parent=self)

    def frame_title(self, i):
        n = len(self.data["energies"])
        if self.data["kind"] == "opt":
            return tr("Step {i} / {n}", i=i + 1, n=n)
        return tr("Point {i} / {n}", i=i + 1, n=n)


#GIF 右半邊的黑底 (3D 軸本身的底色蓋不滿)
def _black_box(figure):
    from matplotlib.patches import Rectangle
    box = Rectangle((0.56, 0.0), 0.44, 1.0, transform=figure.transFigure, color="black", zorder=-10)
    return box


##############################################################################
# 第三段  打開視窗 (給主程式用)
##############################################################################

#輸出資料夾裡這個輸入檔的結果檔; 回傳 ("opt" 或 "scan", 讀檔的函數) 或 None
def find_results(folder, stem):
    folder = Path(folder)
    opt = folder / f"{stem}_opt.xyz"
    csv = folder / f"{stem}_scan.csv"
    xyz = folder / f"{stem}_scan.xyz"
    found = []
    if opt.exists():
        found.append((opt.stat().st_mtime, "opt", lambda: load_optimization(opt)))
    if csv.exists():
        found.append((csv.stat().st_mtime, "scan", lambda: load_scan(csv, xyz)))
    if not found:
        return None
    found.sort(key=lambda f: f[0])                        # 兩種都有的話, 用比較新的
    return found[-1][1], found[-1][2]


def has_results(folder, stem):
    return find_results(folder, stem) is not None


def open_results(parent, folder, stem):
    found = find_results(folder, stem)
    if found is None:
        messagebox.showinfo("PySCF GUI", tr("No results to plot yet.\nRun a scan or a geometry optimization first "
                                            "(results are read from {folder}).", folder=folder), parent=parent)
        return None
    kind, load = found
    try:
        load()
    except (OSError, ValueError) as error:
        messagebox.showerror("PySCF GUI", str(error), parent=parent)
        return None
    title = tr("Results: {name}", name=stem) + "  -  " + (tr("geometry optimization") if kind == "opt" else tr("scan"))
    return ResultViewer(parent, load, title)
