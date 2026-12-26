"""Replace the cluster path in the header of a result file.

GROMACS writes the working directory and the whole command line into the
header of every table it makes. On a shared cluster that path holds an
account name and a project folder, and this repository is public, so the
path is replaced by $ROOT, the variable the scripts of the folder `md` use.

Only the header changes. The numbers below it are untouched.

Use: python3 strip_paths.py ROOT FILE [FILE ...]
     ROOT is the cluster folder to hide, without a trailing slash.
"""
import sys


def clean(path, root):
    text = open(path).read()
    if root not in text:
        return False
    open(path, "w").write(text.replace(root, "$ROOT"))
    return True


root = sys.argv[1]
changed = 0
for path in sys.argv[2:]:
    if clean(path, root):
        changed = changed + 1
print("cleaned %d of %d files" % (changed, len(sys.argv) - 2))
