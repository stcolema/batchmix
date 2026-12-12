import sys, rdata, numpy as np, warnings
warnings.filterwarnings("ignore")
T = rdata.parser.RObjectType
def tagname(o):
    t = getattr(o, 'tag', None)
    try: return t.value.value.decode()
    except Exception: return None
def find(o, name, seen=None):
    """Depth-first search for a pairlist node whose tag is `name`; return its CAR."""
    if o is None or not hasattr(o, 'info'): return None
    if o.info.type == T.LIST and tagname(o) == name: return o.value[0]
    kids = list(o.value) if isinstance(o.value, (list, tuple)) else []
    if getattr(o, 'attributes', None) is not None: kids.append(o.attributes)
    for k in kids:
        r = find(k, name)
        if r is not None: return r
    return None
def chars(o):
    return [c.value.decode() if c.value is not None else None for c in o.value]
def to_np(f):
    p = rdata.parser.parse_file(f)
    e = find(p.object, 'exprs')
    dims = tuple(int(x) for x in np.asarray(find(e.attributes, 'dim').value))
    dn = find(e.attributes, 'dimnames')
    cols = chars(dn.value[1]) if dn is not None and dn.value[1].info.type == T.STR else None
    return np.asarray(e.value).reshape(dims, order='F'), cols
if __name__ == '__main__':
    for f in sys.argv[1:]:
        X, cols = to_np(f); print(f, X.shape, cols[:6])
