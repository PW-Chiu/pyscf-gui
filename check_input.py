##########
# 檢查 PySCF 輸入檔有沒有錯誤 (PySCF GUI 會在背景呼叫這個檔案)
#
# 用法: python check_input.py 輸入檔.inp
# 最後一行印出 JSON: [{"level": "error"/"warning"/"ok", "line": 行號或 null, "message": "..."}]
#   "ok" 那一項另外有 "atoms": [[元素, x, y, z], ...] (第一個建好的分子, 單位 Å)
#
# 檢查三件事:
#   1. 語法錯誤          (Python 的 compile)
#   2. 沒定義的名稱      (pyflakes: 打錯變數名稱、忘了 import ... 算錯誤; 沒用到的 import 算警告)
#   3. 分子能不能建起來  (真的執行輸入檔, 執行到第一個分子 build 完就停; 掃描時 = 第一個點,
#                         所以 SCF/CASSCF 不會真的算; 會抓到元素、基底、電荷/自旋不合等錯誤)
#
# 程式分成四段:
#   第一段  語法檢查
#   第二段  pyflakes 檢查
#   第三段  執行到第一個分子建好就停
#   第四段  主程式
##########
import contextlib
import io
import json
import os
import runpy
import sys
import traceback
from collections import Counter
from pathlib import Path

from i18n import set_language, tr

#GUI 用環境變數 PYSCF_GUI_LANG 告訴這個程式要用哪個語言 ("en" / "zh")
set_language(os.environ.get("PYSCF_GUI_LANG", "en"))


##############################################################################
# 第一段  語法檢查
##############################################################################

def check_syntax(source, script):
    try:
        compile(source, str(script), "exec")
    except SyntaxError as error:
        return [{"level": "error", "line": error.lineno, "message": tr("Syntax error: {msg}", msg=error.msg)}]
    return []


##############################################################################
# 第二段  pyflakes 檢查
##############################################################################

#這幾種一定會讓程式執行失敗, 算錯誤; 其他 (沒用到的 import 等) 算警告
ERROR_TYPES = {"UndefinedName", "UndefinedLocal", "UndefinedExport"}


def check_names(source, script):
    try:
        import ast
        from pyflakes import checker
    except ImportError:
        return [{"level": "warning", "line": None,
                 "message": tr("pyflakes not installed, name check skipped (pip install pyflakes)")}]
    found = checker.Checker(ast.parse(source), filename=str(script))
    results = []
    for msg in sorted(found.messages, key=lambda m: m.lineno):
        level = "error" if type(msg).__name__ in ERROR_TYPES else "warning"
        results.append({"level": level, "line": msg.lineno, "message": pyflakes_message(msg)})
    return results


#pyflakes 常見的訊息翻譯 (其他的照原文)
PYFLAKES_MESSAGES = {
    "undefined name %r": ("undefined name {name}", ["name"]),
    "%r imported but unused": ("{name} imported but unused", ["name"]),
    "local variable %r is assigned to but never used": ("local variable {name} is assigned to but never used", ["name"]),
    "redefinition of unused %r from line %r": ("redefinition of unused {name} from line {line}", ["name", "line"]),
}


def pyflakes_message(msg):
    if msg.message in PYFLAKES_MESSAGES:
        key, names = PYFLAKES_MESSAGES[msg.message]
        return tr(key, **{n: repr(a) for n, a in zip(names, msg.message_args)})
    return msg.message % msg.message_args


##############################################################################
# 第三段  執行到第一個分子建好就停
##############################################################################

class MoleculeBuilt(Exception):
    pass


#例外發生在輸入檔的第幾行 (取 traceback 裡最後一個屬於輸入檔的位置)
def line_in_script(tb, script):
    line = None
    for frame in traceback.extract_tb(tb):
        if Path(frame.filename).resolve() == script:
            line = frame.lineno
    return line


def check_molecule(script):
    from pyscf.gto import mole

    info = {}
    original_build = mole.MoleBase.build

    #分子 build 成功之後, 記下分子的資料, 然後丟出例外讓輸入檔停下來
    def build_then_stop(self, *args, **kwargs):
        result = original_build(self, *args, **kwargs)
        count = Counter(self.atom_symbol(i) for i in range(self.natm))
        info.update(
            formula="".join(f"{el}{n if n > 1 else ''}" for el, n in count.items()),
            nelectron=self.nelectron, charge=self.charge, spin=self.spin,
            basis=str(self.basis), nao=self.nao_nr(),
            #結構 (元素, x, y, z; 單位 Å), 給 GUI 畫 3D 預覽
            atoms=[[self.atom_symbol(i), *map(float, xyz)]
                   for i, xyz in enumerate(self.atom_coords(unit="Angstrom"))],
        )
        raise MoleculeBuilt
        return result

    mole.MoleBase.build = build_then_stop
    sys.argv = [str(script)]
    try:
        #輸入檔自己印的東西不要混進檢查結果
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            runpy.run_path(str(script), run_name="__main__")
    except MoleculeBuilt:
        pass
    except SystemExit:
        pass
    except BaseException as error:
        message = f"{type(error).__name__}: {error}"
        #結構最佳化要用的 geomeTRIC 沒裝: 順便說怎麼裝
        if isinstance(error, ModuleNotFoundError) and error.name == "geometric":
            message += "   " + tr("(geometry optimization needs it: pip install geometric)")
        return [{"level": "error", "line": line_in_script(error.__traceback__, script), "message": message}]

    if not info:
        return [{"level": "warning", "line": None,
                 "message": tr("No molecule was built (no gto.M(...) or mol.build() reached).")}]
    return [{"level": "ok", "line": None,
             "message": tr("Molecule OK: {formula}, {nelectron} electrons, charge {charge}, spin {spin}, "
                           "basis {basis}, {nao} basis functions",
                           **{k: info[k] for k in ["formula", "nelectron", "charge", "spin", "basis", "nao"]}),
             "formula": info["formula"], "atoms": info["atoms"]}]


##############################################################################
# 第四段  主程式
##############################################################################

def main(script):
    script = Path(script).resolve()
    source = script.read_text(encoding="utf-8", errors="replace")
    results = check_syntax(source, script)
    if not results:                                    # 語法錯了就不用往下檢查
        results += check_names(source, script)
        results += check_molecule(script)
    for r in results:                                  # 多行的錯誤訊息合成一行, 清單比較好看
        r["message"] = " ".join(r["message"].splitlines())
    print(json.dumps(results, ensure_ascii=False))


if __name__ == "__main__":
    main(sys.argv[1])
