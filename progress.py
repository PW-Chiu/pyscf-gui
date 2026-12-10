#計算進度的估計 (給主視窗的進度條和「預估完成時間」用)
#
#  掃描: 輸出裡的 "[3/9]" = 算完第 3 點, 共 9 點 -> 進度 = 3/9, 剩下的時間 = 每點平均時間 x 剩下的點數
#  其他 (單點、結構最佳化): 從輸入檔的程式碼看出要算哪幾段 (SCF、MP2、CCSD、(T)、CASSCF、最佳化),
#     每一段再從 PySCF 每一圈印出的收斂量 (|g|、norm(t1,t2)、dE、梯度) 估計這段走到哪裡:
#     收斂量從第一圈的值降到收斂標準, 用對數算比例 (例如 1e-1 -> 1e-3 -> 1e-5 算走了一半)
#     這是估計: 有的段沒有每一圈的輸出 (MP2、(T)), 這時進度停在那一段開始的地方, 算完才往前跳
#  進度只會往前, 不會倒退
import io
import math
import re
import tokenize


##############################################################################
# 第一段  從輸入檔看出要算哪幾段
##############################################################################

#每一段: (名稱, 在程式碼裡代表這一段的名稱, 權重 = 大約佔多少時間)
STAGES = [
    ("SCF", {"HF", "RHF", "UHF", "ROHF", "GHF", "KS", "RKS", "UKS", "ROKS", "GKS", "scf", "dft"}, 1.0),
    ("MP2", {"MP2", "RMP2", "UMP2", "GMP2"}, 1.0),
    ("CCSD", {"CCSD", "RCCSD", "UCCSD", "GCCSD"}, 3.0),
    ("(T)", {"ccsd_t", "CCSD_T"}, 3.0),
    ("CASSCF", {"CASSCF"}, 3.0),
    ("CASCI", {"CASCI"}, 1.0),
]
OPT_NAMES = {"geometric_solver"}       # 結構最佳化 (geomeTRIC)
OPT_SHARE = 0.85                       # 有結構最佳化時, 最佳化佔全部的比例 (剩下的是最後一次單點計算)


#程式碼裡用到的名稱 (註解和字串不算, 例如 print("CCSD(T) energy") 不會被當成要算 CCSD)
def code_names(text):
    names = set()
    try:
        for tok in tokenize.generate_tokens(io.StringIO(text).readline):
            if tok.type == tokenize.NAME:
                names.add(tok.string)
    except (tokenize.TokenError, IndentationError, SyntaxError):
        names.update(re.findall(r"[A-Za-z_]\w*", text))      # 程式碼不完整時退回簡單的找法
    return names


def plan_stages(text):
    names = code_names(text)
    stages = [(name, weight) for name, keys, weight in STAGES if names & keys]
    if not stages:
        stages = [("SCF", 1.0)]                               # 看不出來的話, 至少有 SCF
    return stages, bool(names & OPT_NAMES)


##############################################################################
# 第二段  讀輸出的每一行
##############################################################################

ANSI = re.compile(r"\x1b\[[0-9;]*m")                          # geomeTRIC 的顏色碼
SCAN_POINT = re.compile(r"^\s*\[(\d+)\s*/\s*(\d+)\]")
SCAN_TOTAL = re.compile(r"^Scan:\s*(\d+)\s+points")            # 掃描一開始印的總點數

#每一段: 每一圈的收斂量 (regex, 收斂標準), 這段算完的那一行
ITERATION = {
    "SCF": (re.compile(r"^cycle=\s*\d+\s+E=\s*\S+\s+delta_E=\s*\S+\s+\|g\|=\s*(\S+)"), 3e-5),
    "CCSD": (re.compile(r"^cycle\s*=\s*\d+\s+E_corr\(\w*CCSD\).*norm\(t1,t2\)\s*=\s*(\S+)"), 1e-5),
    "CASSCF": (re.compile(r"^macro iter\s+\d+.*\bdE\s*=\s*(\S+)"), 1e-7),
}
DONE = {
    "SCF": re.compile(r"^(converged SCF energy|SCF not converged)"),
    "MP2": re.compile(r"^E\(\w*MP2\)\s*="),
    "CCSD": re.compile(r"^(\w*CCSD converged|\w*CCSD not converged|E\(\w*CCSD\)\s*=)"),
    "(T)": re.compile(r"CCSD\(T\) correction"),
    "CASSCF": re.compile(r"(CASSCF converged|CASSCF not converged|^CASSCF energy\s*=)"),
    "CASCI": re.compile(r"^CASCI E\s*="),               # CASSCF 開始時也會印一行 CASCI E, 所以只給單純的 CASCI 用
}
OPT_STEP = re.compile(r"^Step\s+(\d+)\s*:.*?\bGrad(?:ient)?\s*=\s*([\d.eE+-]+)/")
#行首才算: PySCF 一開始會把整個輸入檔印出來, 裡面的 print(f"Saved {NAME}_opt.xyz") 不能當成最佳化結束
OPT_DONE = re.compile(r"^(Converged! =D|Maximum iterations reached|Saved [^{}\s]+_opt\.xyz)")
OPT_TARGET = 3e-4                      # geomeTRIC 的收斂標準: 梯度 RMS 3e-4


#收斂量從 first 降到 target, 現在是 now: 走了多少 (0 ~ 0.95; 0.95 以上要等那段真的算完)
def log_fraction(first, now, target):
    if first is None or now is None or first <= target:
        return 0.0
    if now <= 0:
        return 0.95
    f = math.log(first / now) / math.log(first / target)
    return min(max(f, 0.0), 0.95)


class ProgressEstimator:

    def __init__(self, script_text):
        self.stages, self.optimize = plan_stages(script_text)
        self.names = [name for name, _ in self.stages]
        self.done = [0.0] * len(self.stages)                  # 每一段走了多少 (0 ~ 1)
        self.current = 0                                      # 現在在第幾段
        self.first = None                                     # 這一段第一圈的收斂量
        self.opt_running = self.optimize                      # 還在最佳化 (這時每一步的 SCF 等不算)
        self.opt_first = None
        self.opt_fraction = 0.0
        self.opt_step = None
        self.scan = None                                      # (第幾點, 總點數, 算完那一點時的秒數)
        self.best = 0.0                                       # 到目前為止的進度 (只會往前)
        self.started = False                                  # 看到第一行認得的輸出了沒 (之前是 Python 在載入 PySCF)

    #讀一行輸出; seconds = 這時已經花的秒數
    def feed(self, line, seconds):
        line = ANSI.sub("", line).strip()
        found = SCAN_POINT.match(line)
        if found:
            self.scan = (int(found.group(1)), int(found.group(2)), seconds)
            return
        found = SCAN_TOTAL.match(line)
        if found and self.scan is None:
            self.scan = (0, int(found.group(1)), seconds)     # 第 0 點: 還沒有算完的點
            return
        if self.opt_running:
            self._feed_optimization(line)
            return
        self._feed_stage(line)

    def _feed_optimization(self, line):
        found = OPT_STEP.match(line)
        if found:
            self.started = True
            self.opt_step = int(found.group(1))
            grad = float(found.group(2))
            if self.opt_first is None:
                self.opt_first = grad
            self.opt_fraction = max(self.opt_fraction, log_fraction(self.opt_first, grad, OPT_TARGET))
        elif OPT_DONE.search(line):
            self.started = True
            self.opt_running = False
            self.opt_fraction = 1.0

    def _feed_stage(self, line):
        #後面的段開始 (或算完) 了 -> 前面的段都算完
        for k in range(self.current, len(self.names)):
            name = self.names[k]
            iteration = ITERATION.get(name)
            if DONE[name].search(line):
                self.started = True
                self._finish_up_to(k)
                self.current = min(k + 1, len(self.names) - 1)
                self.first = None
                return
            if iteration and iteration[0].match(line):
                self.started = True
                if k > self.current:
                    self._finish_up_to(k - 1)
                    self.current = k
                    self.first = None
                value = abs(float(iteration[0].match(line).group(1)))
                if self.first is None:
                    self.first = value
                self.done[k] = max(self.done[k], log_fraction(self.first, value, iteration[1]))
                return

    def _finish_up_to(self, k):
        for i in range(k + 1):
            self.done[i] = 1.0

    ##########################################################################
    # 第三段  進度和剩下的時間
    ##########################################################################

    def is_scan(self):
        return self.scan is not None

    #進度 (0 ~ 1)
    def fraction(self):
        if self.scan:
            n, total, _ = self.scan
            f = n / max(total, 1)
        else:
            total_weight = sum(w for _, w in self.stages)
            single = sum(w * d for (_, w), d in zip(self.stages, self.done)) / total_weight
            f = OPT_SHARE * self.opt_fraction + (1 - OPT_SHARE) * single if self.optimize else single
        #計算還在跑的時候最多 99% (最後存檔、結束程式也要時間); 真的結束時主視窗才設成 100%
        self.best = max(self.best, min(f, 0.99))
        return self.best

    #現在在算什麼 (顯示用的文字的 key 和參數)
    def stage_text(self):
        if self.scan:
            n, total, _ = self.scan
            return "Point {n} / {total}", {"n": n, "total": total}
        if self.opt_running:
            if self.opt_step is None:
                return "Optimization: starting", {}
            return "Optimization step {n}", {"n": self.opt_step}
        if not self.started:
            return "Starting ...", {}
        return "{stage}", {"stage": self.names[self.current]}

    #估計還要幾秒; 還估不出來時 None
    #  掃描: 用算完的點的平均時間
    #  其他: 已花的時間 x (還沒做的比例 / 已做的比例), 進度到 5% 以上、算了 5 秒以上才估
    def seconds_left(self, seconds):
        if self.scan:
            n, total, done_at = self.scan
            if n >= total:
                return 0.0
            if n == 0:
                return None                                   # 還沒有算完的點, 估不出來
            return max(done_at / n * (total - n) - (seconds - done_at), 0.0)
        f = self.fraction()
        if f < 0.05 or seconds < 5:
            return None
        return seconds * (1 - f) / f
