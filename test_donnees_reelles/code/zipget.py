"""Extract chosen members of the public Kaggle archive by HTTP range. usage: zipget.py <outdir> <member>..."""
import subprocess,struct,sys,zlib,os
u="https://www.kaggle.com/api/v1/datasets/download/gpxlcj/xtraffic?datasetVersionNumber=5"
def loc():
    h=subprocess.run(["curl","-sSI","-m","30","-X","GET",u],capture_output=True,text=True).stdout
    for l in h.splitlines():
        if l.lower().startswith("location:"): return l.split(":",1)[1].strip()
    sys.exit(h[:600])
L=os.environ.get("SIGNED") or loc(); rng=lambda r: subprocess.run(["curl","-sS","-m","60","-r",r,L],capture_output=True).stdout
t=rng("-400000"); p=t.find(b"PK\x01\x02"); M={}
while p>=0 and t[p:p+4]==b"PK\x01\x02":
    f=struct.unpack("<4s6H3L5H2L",t[p:p+46]); n,x,c=f[10],f[11],f[12]; nm=t[p+46:p+46+n].decode(); e=t[p+46+n:p+46+n+x]
    us,cs,of=f[9],f[8],f[16]; q=0
    while q+4<=len(e):
        i,s=struct.unpack("<HH",e[q:q+4]); d=e[q+4:q+4+s]; q+=4+s
        if i==1:
            v=list(struct.unpack("<%dQ"%(s//8),d[:s//8*8]))
            if us==0xffffffff: us=v.pop(0)
            if cs==0xffffffff: cs=v.pop(0)
            if of==0xffffffff: of=v.pop(0)
    M[nm]=(f[4],f[7],cs,us,of); p+=46+n+x+c
if len(sys.argv)<3: [print(k,v) for k,v in M.items()]; sys.exit()
for nm in sys.argv[2:]:
    me,crc,cs,us,of=M[nm]; h=rng(f"{of}-{of+29}"); a,b=struct.unpack("<HH",h[26:30]); s=of+30+a+b
    P=subprocess.Popen(["curl","-sS","--retry","3","-r",f"{s}-{s+cs-1}",L],stdout=subprocess.PIPE); z=zlib.decompressobj(-15) if me==8 else None; k=0; o=0
    dst=os.path.join(sys.argv[1],os.path.basename(nm))
    with open(dst+".part","wb") as w:
        while True:
            d=P.stdout.read(1<<20)
            if not d: break
            d=z.decompress(d) if z else d; k=zlib.crc32(d,k); o+=len(d); w.write(d)
    good=o==us and k==crc; print(nm,cs,us,"crc ok" if good else "BAD")
    if good: os.replace(dst+".part",dst)
