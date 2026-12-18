import ctypes, numpy as np, os
lib = ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'libsim.so'))
IP = ctypes.POINTER(ctypes.c_int); DP = ctypes.POINTER(ctypes.c_double)
lib.run_point.argtypes = [ctypes.c_int]*3 + [IP, IP] + [ctypes.c_int]*2 + [IP, IP] + [ctypes.c_int]*2 + [IP, ctypes.c_double, ctypes.c_int, ctypes.c_double, ctypes.c_uint64, DP, DP, DP]

def oct2dec(x): return int(str(x), 8)

def poly2trellis(nu, gens, fb=None):
    """Meme convention que Matlab : etat = registre, bit entrant en poids fort ; 1er generateur = bit de poids fort de la sortie."""
    m = nu - 1; S = 2**m; ns = len(gens)
    G = [oct2dec(g) for g in gens]; F = oct2dec(fb) if fb is not None else None
    nx = np.zeros((S, 2), int); ou = np.zeros((S, 2), int)
    par = lambda v: bin(v).count('1') & 1
    for s in range(S):
        for u in range(2):
            a = u if F is None else u ^ par((F & (S - 1)) & s)   # bit qui entre dans le registre
            reg = (a << m) | s
            nx[s, u] = (a << (m - 1)) | (s >> 1)
            o = 0
            for g in G:
                b = par(g & reg) if (F is None or g != F) else u  # g == fb : sortie systematique
                o = (o << 1) | b
            ou[s, u] = o
    return dict(S=S, m=m, ns=ns, nx=nx, ou=ou, nu=nu)

def point(te, td, K, g, sigma2, nerr, nmax, seed):
    ip = lambda a: np.ascontiguousarray(a, dtype=np.intc).ctypes.data_as(IP)
    gg = np.array(g if g else [0], dtype=np.intc)
    be, pe, pq = ctypes.c_double(), ctypes.c_double(), ctypes.c_double()
    A = [np.ascontiguousarray(x, dtype=np.intc) for x in (te['nx'], te['ou'], td['nx'], td['ou'], gg)]
    lib.run_point(te['S'], te['m'], te['ns'], A[0].ctypes.data_as(IP), A[1].ctypes.data_as(IP),
                  td['S'], td['m'], A[2].ctypes.data_as(IP), A[3].ctypes.data_as(IP),
                  K, len(g) if g else 0, A[4].ctypes.data_as(IP), sigma2, nerr, nmax, seed,
                  ctypes.byref(be), ctypes.byref(pe), ctypes.byref(pq))
    return be.value, pe.value, pq.value
