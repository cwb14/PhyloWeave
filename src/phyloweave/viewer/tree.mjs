// The species tree: read Newick, keep some genomes, and turn branches so one genome comes first.

export function parseNewick(text) {
  let i = 0;
  const s = String(text).trim();
  const word = () => { const m = /^[^,():;]*/.exec(s.slice(i))[0]; i += m.length; return m.trim(); };
  function node() {
    const n = { ch: [], name: "", len: 0 };
    if (s[i] === "(") {
      do { i++; n.ch.push(node()); } while (s[i] === ",");
      if (s[i] === ")") i++;
    }
    n.name = word().replace(/^'|'$/g, "");
    if (s[i] === ":") { i++; n.len = parseFloat(word()) || 0; }
    return n;
  }
  return node();
}

export function tips(n) {
  return n.ch.length ? n.ch.flatMap(tips) : [n.name];
}

// A copy with only the genomes in `keep`; branch lengths add up along what is removed.
export function prune(n, keep) {
  if (!n.ch.length) return keep.has(n.name) ? { ch: [], name: n.name, len: n.len } : null;
  const ch = n.ch.map(c => prune(c, keep)).filter(Boolean);
  if (!ch.length) return null;
  if (ch.length === 1) { ch[0].len += n.len; return ch[0]; }
  return { ch, name: "", len: n.len };
}

export const nodeKey = n => tips(n).sort().join("|");

// A copy in which every node named in `swaps` (by its genomes, sorted, joined with |) has its
// branches reversed, and then the branch holding `first` comes first at every fork.
export function arrange(n, first, swaps = []) {
  const ch = n.ch.map(c => arrange(c, first, swaps));
  const out = { ...n, ch };
  if (ch.length && swaps.includes(nodeKey(out))) out.ch.reverse();
  if (first != null) {
    const k = out.ch.findIndex(c => tips(c).includes(first));
    if (k > 0) out.ch.unshift(...out.ch.splice(k, 1));
  }
  return out;
}

export function tipOrder(tree, first, swaps = []) {
  return tree ? tips(arrange(tree, first, swaps)) : [];
}
