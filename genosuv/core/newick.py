"""The one Newick parser (node objects with parent/children/idx). Every phylogenetic module reads trees through `genosuv.phylo.parse_newick`,
which is this function. `studyio.parse_newick` is a different, lossless dict reader kept on purpose (see tests/test_core_primitives.py)."""
import re


class _Node:
    __slots__ = ("name", "length", "parent", "children", "idx")

    def __init__(self, parent=None):
        self.name, self.length, self.parent, self.children, self.idx = "", 0.0, parent, [], -1


def parse_newick(text: str):
    """Newick -> (root, nodes). Handles quoted names, [comments], internal labels (support values)
    and a missing branch length (0). Raises ValueError on malformed input."""
    s = re.sub(r"\[[^\]]*\]", "", text or "").strip()
    if not s.endswith(";"):
        s += ";"
    s = s[:-1].strip()
    if not s or s[0] != "(":
        raise ValueError("not a Newick tree with at least one clade")
    nodes: list = []

    def new(parent):
        n = _Node(parent)
        n.idx = len(nodes)
        nodes.append(n)
        if parent is not None:
            parent.children.append(n)
        return n

    i = 0

    def label_and_length(cur):
        nonlocal i
        if i < len(s) and s[i] == "'":
            j = s.index("'", i + 1)
            cur.name = s[i + 1:j]
            i = j + 1
        else:
            j = i
            while j < len(s) and s[j] not in "(),:;":
                j += 1
            cur.name = s[i:j].strip()
            i = j
        if i < len(s) and s[i] == ":":
            j = i + 1
            while j < len(s) and s[j] not in "(),;":
                j += 1
            try:
                cur.length = float(s[i + 1:j])
            except ValueError:
                raise ValueError(f"bad branch length {s[i + 1:j]!r}")
            i = j

    root = new(None)
    cur = new(root)
    i = 1
    while i < len(s):
        c = s[i]
        if c == "(":
            cur = new(cur)
            i += 1
        elif c == ",":
            cur = new(cur.parent)
            i += 1
        elif c == ")":
            cur = cur.parent
            if cur is None:
                raise ValueError("unbalanced parentheses")
            i += 1
            label_and_length(cur)
        else:
            label_and_length(cur)
    if cur is not root:
        raise ValueError("unbalanced parentheses")
    return root, nodes
