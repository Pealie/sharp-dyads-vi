# SPDX-License-Identifier: Apache-2.0
"""Offline audit of Sharp Dyads VI. No network, Lean process or external packages."""
import argparse
from collections import Counter
from decimal import Decimal as D, localcontext
from fractions import Fraction as Q
from hashlib import sha1, sha256
import json
from pathlib import Path
import re
import decode as dc

ROOT = Path(__file__).resolve().parents[1]
E = ROOT/'evidence'
def require(b, problem):
    if not b:
        raise ValueError(problem)

def obj(p):
    return json.loads(p.read_bytes())

def fraction(s):
    return Q(int(s['numerator']),int(s['denominator']))

def dec(x,n=25):
    with localcontext() as ctx:
        ctx.prec=n
        return str(D(x.numerator)/D(x.denominator))

def receipt(rec, p, snap, rows):
    m = (p/'submission.json').read_bytes()
    src = (p/'Solution.lean').read_bytes()
    log = (p/'verifier.log').read_text(encoding='utf-8')
    a = obj(p/'attestation.json')
    spec = json.loads(m)
    sid = rec['id']
    require(sha1(b'blob %d\0'%len(src)+src).hexdigest()==rec['sourceBlob'], 'Git blob')
    require(sha256(src).hexdigest()==rec['sourceSha256'], 'source digest')
    require(sha256(b'submission.json\0'+m+b'proof/Solution.lean\0'+src).hexdigest()==rec['proofSha256'], 'archive digest')
    core=src[src.index(b'section\nopen Lean Elab Command'):re.search(rb'^#board_run 31 .+?\n',src,re.M).end()]
    require(sha256(core).hexdigest()==snap['commonCoreSha256'],'core digest')
    require(a['submissionId']==spec['id']==sid and a['author']==spec['author']==dict(github='Pealie',displayName='N Thomson'),'identity')
    require(a['previousRecordId']==rec['previous'],'baseline')
    require(a['track']==spec['track']==rec['track'] and a['verifiedAt']==rec['verifiedAt'],'track or time')
    require(set(a['permittedAxioms'])=={'propext','Classical.choice','Quot.sound'},'axiom policy')
    require(a['rhFoundationCommit']=='72fead102f663d5c7a407964a13dc0cf9d977207','foundation')
    require(set(a['theoremNames'])=={spec['proof'][f] for f in ('theorem','cumulativeTheorem','improvementTheorem')},'declaration names')
    require(a['result']=='kernel-verified' and set(a['kernels'])=={'lean','nanoda'},'verdict')
    require(a['compactReplay']['solutionSha256']==rec['solutionSha256'],'export')
    for s in (a['compactReplay']['referenceSha256'],rec['solutionSha256'],'Official memory retry: 28 GiB',
              'Checked %d declarations with no errors'%rec['checked'],'Lean default kernel accepts the solution',
              'Matched target declarations and checked axiom dependencies: #[riemannHypothesis,',
              'allowlist: #[propext, Classical.choice, Quot.sound]'):
        require(s in log,'log: '+s)
    times=list(map(int,re.findall(r'completed in (\d+) seconds',log)))
    require(times==rec['stages'] and sum(times)==rec['stageTotalSeconds'],'stages')
    row,=[r for r in rows if r['id']==sid]
    require(row['exactRational']==a['score']==spec['score']==rec['score'],'score')
    score=fraction(a['score'])
    rivals=[r for r in rows if r['id']!=sid and r['track']==rec['track']]
    def high(r):
        return fraction(r['exactRational']) if r['exactRational'] else Q(r['scoreDecimal'])+Q(1,10**30)
    require(score>max(map(high,rivals)),'snapshot rank')
    old,=[r for r in rivals if r['id']==rec['previous']]
    require(high(old)==max(map(high,rivals)),'previous record')
    print(sid, 'PASS, stage seconds',sum(times),'rank 1 of',1+len(rivals),'at snapshot')
    return core,score,high(old)

def totals(data,cls,tr):
    a,b,c=cls
    o=data['signed']
    t=data['S']<<52
    bp=ac=bc=other=0
    for k,weight in data['bounds'].items():
        if k in o:
            bp+=c[k]*o[k]
            ac+=abs(a[k]-c[k])*weight
            bc+=abs(b[k]-c[k])*weight
        else:
            other+=(abs(a[k])+abs(b[k])+abs(c[k]))*weight
    vals=dict(trace=Q(tr,data['QD']*data['QL']**2*2**64),signed=Q(bp,t*data['QO']),
              ac=Q(ac,t<<104),bc=Q(bc,t<<104),other=Q(other,t<<104))
    vals['penalty']=vals['ac']+vals['bc']+vals['other']
    vals['value']=vals['trace']+vals['signed']-vals['penalty']
    return vals,(tr,bp,ac+bc+other)

def analyse(data,step):
    u=[data['factors'][rs[0][1]] for ts,rs in data['partitions'][0][1]]
    vals,lits=totals(data,data['cls'],dc.trace(data,u))
    require(lits==tuple(data[j] for j in ('trLit','bpLit','eiLit')),'trace or event witness')
    require(len(data['signed'])==28203 and len(data['bounds'])==39903,'event counts')
    require(0<=vals['value']-data['target']<step,'rounding interval')
    return vals

def mixed(old,new,mask):
    # Each stored block is subtracted from the indicated classes. Replace
    # the four factors at their actual positions without altering any others.
    cls=[r.copy() for r in old['cls']]
    for bit,(pos,classes) in enumerate(((0,[0]),(1,[1,2]),(9,[1]),(10,[2]))):
        if mask & 1<<bit:
            x,y=old['blocks'][pos],new['blocks'][pos]
            for k in x.keys()|y.keys():
                for j in classes:
                    cls[j][k]+=old['cm']*(x.get(k,0)-y.get(k,0))
    tr=(new if mask&1 else old)['trLit']
    return totals(old,cls,tr)[0]

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--chunks',type=Path,help='write expanded VI command chunks to a new directory')
    p.add_argument('--ledger',type=Path,help='compare a full records.json from the pinned checkpoint')
    args=p.parse_args()
    snap=obj(E/'identifiers.json')
    rows=obj(E/'rankings.json')
    if args.ledger:
        fields=('id','track','scoreDecimal','exactRational')
        check=[{k:r.get(k) for k in fields if k in r} for r in obj(args.ledger) if r['track'] in ('critical-line','simple-zeros')]
        require(check==rows,'wrong ledger or changed projection')
    (x,d,d0),(y,s,s0)=[receipt(r,E/k,snap,rows) for r,k in zip(snap['records'],('distinct','simple'))]
    require(x==y and s==2*d-1,'core or transfer')
    require(d0==fraction(obj(E/'predecessor/submission.json')['score']) and s0==fraction(obj(E/'batchelor.json')['score']),'predecessor score')
    src=E/'distinct/Solution.lean'
    base=E/'predecessor/Solution.lean'
    chunks=dc.read_bytes(src)[2]
    require(chunks==dc.read_bytes(E/'simple/Solution.lean')[2],'chunks')
    changed=[i for i,(l,r) in enumerate(zip(chunks,dc.read_bytes(base)[2])) if l!=r]
    require(changed==[0,6,14,25,31],'chunk changes')
    print('32 common chunks. Changed text chunks against predecessor:',changed)
    if args.chunks:
        args.chunks.mkdir()
        for i,z in enumerate(chunks):
            (args.chunks/f'{i:02d}.lean').write_bytes(z)
    old,new=dc.read_events(base),dc.read_events(src)
    require((old['target'],new['target'])==(d0,d),'packed values')
    for key in ('bounds','signed','codes','DN','LN','cm','partitions','S','QD','QL','QO'):
        require(old[key]==new[key],key)
    require([i for i,(u,v) in enumerate(zip(old['blocks'],new['blocks'])) if u!=v]==[0,1,9,10],'affected blocks')
    u,v=analyse(old,Q(1,10**198)),analyse(new,Q(1,2*10**198))
    for data in (old,new):
        summary=[]
        for j in (0,1,9,10):
            mat=[data['factors'][rs[0][1]] for ts,rs in data['partitions'][j][1]]
            summary.append((len(mat),len(mat[0]),sum(any(col) for col in zip(*mat))))
        print('Y1M,m2,Z2,Z3 (rows,width,active columns)',summary)
    require((d*10**198).denominator==1,'score grid')
    print('percentage fall in penalty:',dec(100*(1-v['penalty']/u['penalty'])))
    print('share of unsigned penalty in VI (%):',dec(100*v['other']/v['penalty']))
    from weight import check
    check(new)
    print('39903 keys: 28203 signed, 11700 unsigned')
    print('component,predecessor,VI,change')
    for k in u:
        print(','.join((k,dec(u[k]),dec(v[k]),dec(v[k]-u[k]))))
    print('d* - d',dec(v['value']-d))
    print('exact numerator of d with denominator 10^198:',int(d*10**198))
    print('percentages d,s:',dec(d*100),dec(s*100))
    print('gains (pp) distinct, simple, simple against transfer:',dec(100*(d-d0)),dec(100*(s-s0)),dec(200*(d-d0)))
    pairs=[(ts[0][1],ts[0][2]) for ts,rs in new['partitions'][9][1]]
    freq=Counter(dc.pair(l+j,r+i) for l,r in pairs for i,j in pairs)
    print('sign support:',len(freq),'signed',len(freq.keys()&new['signed'].keys()),'fibre sizes',sorted(Counter(freq.values()).items()))
    print('factor controls: Y1M,m2,Z2,Z3 (1=VI), change in objective times 10^6')
    for mask in range(16):
        z=mixed(old,new,mask)
        if mask in (0,15):
            require(z==(u if mask==0 else v),'endpoint mismatch')
        print(format(mask,'04b')[::-1],dec((z['value']-u['value'])*10**6,16))
    print('PASS. Offline evidence and rational arithmetic only.')
if __name__=='__main__':
    main()
