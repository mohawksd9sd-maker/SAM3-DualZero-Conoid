import time, sys
from hdr import *
for a in [int(x) for x in sys.argv[1:]]:
    t = time.time(); op = build((a, a, 0)); print(a, op["dim"], op["cas"], [len(op["b"][k]) for k in range(6)], f"{time.time()-t:.1f}s", flush=True)
