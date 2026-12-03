# Replace the FLEP-seq2 block of build_html.py (from "# FLEP-seq2 mouse organs" up to "# Library methods") by flep18_block.py.
# Backup: build_html_before_flep18.py.
import shutil
p = "build_html.py"
shutil.copy(p, "build_html_before_flep18.py")
s = open(p, encoding="utf-8").read()
a = s.index("# FLEP-seq2 mouse organs")
b = s.index("# Library methods")
blk = open("flep18_block.py", encoding="utf-8").read()
s = s[:a] + blk + s[b:]
open(p, "w", encoding="utf-8", newline="\n").write(s)
print("spliced", b - a, "->", len(blk), "chars")
