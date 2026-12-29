MUL=[[0]*16 for _ in range(16)]
for a in range(16):
    for b in range(16):
        r,x,y=0,a,b
        while y:
            if y&1: r^=x
            y>>=1; x<<=1
            if x&16: x^=0x13
        MUL[a][b]=r
INV=[0]*16
for a in range(1,16):
    for b in range(1,16):
        if MUL[a][b]==1: INV[a]=b
