import itertools,sys
def words(m):
    S=set()
    for w in itertools.product('BT',repeat=m):
        w=''.join(w); s=w.translate(str.maketrans('BT','TB')); S.add(min(w,w[::-1],s,s[::-1]))
    return sorted(S)
print(*words(int(sys.argv[1])-2))
