"""Minimal Newick reader with the two tree queries placement needs.

FastTree and IQ-TREE write unrooted trees as an arbitrary rooting with
support values as internal node labels. The tree is held as an undirected
graph so it can be re-rooted freely; the support of a node in the file
belongs to the edge above that node, and stays with that edge.
"""

from __future__ import annotations

from dataclasses import dataclass, field


@dataclass
class Tree:
    names: dict[int, str] = field(default_factory=dict)  # leaf node -> name
    adj: dict[int, dict[int, float]] = field(default_factory=dict)  # node -> {nbr: length}
    support: dict[frozenset, float] = field(default_factory=dict)  # edge -> support

    def leaf(self, name: str) -> int:
        for node, n in self.names.items():
            if n == name:
                return node
        raise KeyError(name)

    def leaves(self) -> list[str]:
        return list(self.names.values())

    def distances_from(self, name: str) -> dict[str, float]:
        """Patristic distance from one leaf to every other leaf."""
        start = self.leaf(name)
        dist = {start: 0.0}
        stack = [start]
        while stack:
            u = stack.pop()
            for v, w in self.adj[u].items():
                if v not in dist:
                    dist[v] = dist[u] + w
                    stack.append(v)
        return {self.names[n]: d for n, d in dist.items() if n in self.names and n != start}

    def sister(self, query: str, outgroup: str) -> tuple[list[str], float | None]:
        """Root on `outgroup`; return the leaves of the query's sister group and
        the support of the clade (query + sister)."""
        root = self.leaf(outgroup)
        parent = {root: -1}
        order = [root]
        for u in order:
            for v in self.adj[u]:
                if v not in parent:
                    parent[v] = u
                    order.append(v)
        q = self.leaf(query)
        p = parent[q]
        children: dict[int, list[int]] = {}
        for v, u in parent.items():
            if u >= 0:
                children.setdefault(u, []).append(v)
        sister_leaves: list[str] = []
        stack = [c for c in children.get(p, []) if c != q]
        while stack:
            u = stack.pop()
            if u in self.names:
                sister_leaves.append(self.names[u])
            stack.extend(children.get(u, []))
        gp = parent.get(p, -1)
        sup = self.support.get(frozenset((p, gp))) if gp >= 0 else None
        return sorted(sister_leaves), sup


def parse_newick(text: str) -> Tree:
    text = text.strip()
    if text.endswith(";"):
        text = text[:-1]
    tree = Tree()
    counter = [0]

    def new_node() -> int:
        counter[0] += 1
        tree.adj[counter[0]] = {}
        return counter[0]

    i = 0
    n = len(text)

    def read_label() -> tuple[str, float]:
        nonlocal i
        start = i
        if i < n and text[i] == "'":
            j = text.index("'", i + 1)
            label = text[i + 1 : j]
            i = j + 1
        else:
            while i < n and text[i] not in ":,()":
                i += 1
            label = text[start:i].strip()
        length = 0.0
        if i < n and text[i] == ":":
            i += 1
            s = i
            while i < n and text[i] not in ",()":
                i += 1
            length = float(text[s:i])
        return label, length

    def parse_subtree() -> tuple[int, str, float]:
        nonlocal i
        node = new_node()
        if text[i] == "(":
            i += 1
            while True:
                child, label, length = parse_subtree()
                tree.adj[node][child] = length
                tree.adj[child][node] = length
                if child not in tree.names and label:
                    try:
                        tree.support[frozenset((node, child))] = float(label)
                    except ValueError:
                        pass
                if text[i] == ",":
                    i += 1
                    continue
                if text[i] == ")":
                    i += 1
                    break
                raise ValueError(f"bad newick at {i}")
            label, length = read_label()
            return node, label, length
        label, length = read_label()
        tree.names[node] = label
        return node, label, length

    parse_subtree()
    return tree
