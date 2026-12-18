#!/usr/bin/env python3
"""Differential fuzz: `fast_tpp extract` vs upstream TRANSIT tpp_tools.py (extract_staggered,
select_reads, extract_barcodes), on random read pairs built to hit the edge cases: Tn prefix at
offsets 0-26 with 0-3 mismatches and N's, ADAPTER2 anywhere (incl. inside the prefix), const1/
const2/const3 with mismatches and shifted starts, UMIs 0-20 nt, reads 30-151 nt.

Usage: TPP_TOOLS=/path/to/transit/src/pytpp/tpp_tools.py \
       python3 -I fuzz_extract.py FAST_TPP_BIN SEED N_PAIRS WORKDIR [MISMATCHES]
Prints one line; `mismatches=0` and equal counters mean read-for-read identical output.
"""
import sys, random, gzip, subprocess, os, importlib.util, types
spec = importlib.util.spec_from_file_location("tpp_tools", os.environ.get("TPP_TOOLS", "tpp_tools.py"))
T = importlib.util.module_from_spec(spec); spec.loader.exec_module(T)
T.message = lambda s: None
binp, seed, N, wd = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
os.makedirs(wd, exist_ok=True)
rng = random.Random(seed)
TN="ACTTATCAGCCAACCTGTTA"; AD2="TACCACGACCA"
C1="GATGGCCGGTGGATTTGTG"; C2="TGGTCGTGGTAT"; C3="TAACAGGTTGGCTGATAAG"
def rs(n, alpha="ACGT"): return "".join(rng.choice(alpha) for _ in range(n))
def mut(s, k):
    s=list(s)
    for _ in range(k):
        i=rng.randrange(len(s)); s[i]=rng.choice("ACGTN".replace(s[i],""))
    return "".join(s)
def r1():
    L = rng.choice([30,50,75,100,150,151])
    parts = [rs(rng.randint(0,26))]
    if rng.random()<0.85: parts.append(mut(TN, rng.choice([0,0,0,1,1,2,3])))
    parts.append(rs(rng.randint(0,140), "ACGTN" if rng.random()<0.1 else "ACGT"))
    if rng.random()<0.3: parts.insert(rng.randint(0,len(parts)), mut(AD2, rng.choice([0,1,2])))
    s="".join(parts)+rs(200)
    return s[:L]
def r2():
    L = rng.choice([30,50,75,100,150,151])
    parts=[rs(rng.choice([0,0,0,1,2,5]))]
    if rng.random()<0.85: parts.append(mut(C1, rng.choice([0,0,1,1,2,3])))
    parts.append(rs(rng.randint(0,20)))
    if rng.random()<0.9: parts.append(mut(C2, rng.choice([0,0,1,2])))
    parts.append(rs(rng.randint(0,120)))
    if rng.random()<0.3: parts.append(mut(C3, rng.choice([0,1,2])))
    s="".join(parts)+rs(200)
    return s[:L]
R1=[r1() for _ in range(N)]; R2=[r2() for _ in range(N)]
def wfq(path, reads):
    with gzip.open(path,"wt") as f:
        for i,s in enumerate(reads): f.write(f"@r{i} x\n{s}\n+\n{'I'*len(s)}\n")
wfq(f"{wd}/R1.fq.gz",R1); wfq(f"{wd}/R2.fq.gz",R2)
mm = int(sys.argv[5]) if len(sys.argv)>5 else 1
out = subprocess.run([binp,"extract","--r1",f"{wd}/R1.fq.gz","--r2",f"{wd}/R2.fq.gz","--stats-tmp",f"{wd}/st","--mm",str(mm)],capture_output=True,text=True,check=True).stdout.split("\n")
C=[]
for i in range(0,len(out)-1,4):
    n1,s1,n2,s2=out[i:i+4]; bc=n1.split("|")[1]; C.append((s1,bc,s2))
# Python reference: same upstream functions
with open(f"{wd}/reads1","w") as f:
    for i,s in enumerate(R1): f.write(f">r{i}\n{s}\n")
with open(f"{wd}/reads2","w") as f:
    for i,s in enumerate(R2): f.write(f">r{i}\n{s}\n")
v=types.SimpleNamespace(prefix=TN,primer_start_window=(0,20),window=None,window_size=-1,barseq_catalog_out=None,mm1=mm,minReadLen=20)
T.extract_staggered(f"{wd}/reads1",f"{wd}/trimmed1",v)
T.select_reads(f"{wd}/trimmed1",f"{wd}/reads2",f"{wd}/trimmed2")
T.extract_barcodes(f"{wd}/trimmed2",f"{wd}/bc2",f"{wd}/gen2",mm)
def seqs(p): return [l.rstrip() for l in open(p) if not l.startswith(">")]
P=list(zip(seqs(f"{wd}/trimmed1"),seqs(f"{wd}/bc2"),seqs(f"{wd}/gen2")))
st=dict(l.split() for l in open(f"{wd}/st"))
bad=sum(1 for a,b in zip(C,P) if a!=b)
print(f"seed={seed} mm={mm} pairs={N} trimmed C={len(C)} Py={len(P)} mismatches={bad} tot_tgtta C={st['tot_tgtta']} Py={v.tot_tgtta} trunc C={st['truncated_reads']} Py={v.truncated_reads} failedbc={sum(1 for p in P if p[1]=='XXXXXXXXXX')}")
for a,b in list((a,b) for a,b in zip(C,P) if a!=b)[:3]: print(" C:",a,"\n P:",b)
