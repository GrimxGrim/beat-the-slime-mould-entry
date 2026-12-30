"""Beat the slime mould: greedy coverage lines + detour/cut repair + prune.

Recipe: seed a peak backbone (minimum spanning tree plus nearest-peak links),
then greedily add the candidate track segment that newly covers the most
people per kilometre until about 76% of people live within 1 km of track. Split
segments where they cross so crossings connect for free, then add the
shortcut/cycle segment with the best detour-plus-cut-off improvement per
kilometre until mean peak detour and cut-off share meet their targets, and
finally prune any segment whose removal keeps all three targets. The whole
build is repeated on several grid placements and the shortest feasible
network is kept. Deterministic; no internet, no stored networks.
"""
import json,sys,math,heapq,os
def dist(a,b): return math.hypot(a[0]-b[0],a[1]-b[1])

def build(people,peaks,cfg):
    S,TH,COVT,DETT,CUTT,MAXE,OX,OY,ALPHA,KNN = cfg
    NP=len(peaks)
    total=sum(p[2] for p in people)
    # people buckets 2km
    buck={}
    for idx,(px,py,w) in enumerate(people):
        buck.setdefault((int((px+30)//2),int((py+30)//2)),[]).append(idx)
    def local_pop(x,y,r):
        s=0.0
        for bx in range(int((x-r+30)//2),int((x+r+30)//2)+1):
            for by in range(int((y-r+30)//2),int((y+r+30)//2)+1):
                for idx in buck.get((bx,by),[]):
                    px,py,w=people[idx]
                    if (px-x)**2+(py-y)**2<=r*r: s+=w
        return s
    nodes=list(peaks)
    x=-28.0+OX
    while x<=28.01:
        y=-28.0+OY
        while y<=28.01:
            if local_pop(x,y,S*0.95)>total*TH and min(dist((x,y),p) for p in peaks)>1.0:
                nodes.append((x,y))
            y+=S
        x+=S
    n=len(nodes)
    # candidate edges
    cand=[]
    for i in range(n):
        for j in range(i+1,n):
            L=dist(nodes[i],nodes[j])
            if L<=MAXE or (i<NP and j<NP):
                cand.append((i,j,L))
    # coverage sets per candidate
    def seg_people(a,b):
        A,B=nodes[a],nodes[b]; out=[]
        minx,maxx=min(A[0],B[0])-1,max(A[0],B[0])+1
        miny,maxy=min(A[1],B[1])-1,max(A[1],B[1])+1
        vx,vy=B[0]-A[0],B[1]-A[1]; LL=vx*vx+vy*vy
        for bx in range(int((minx+30)//2),int((maxx+30)//2)+1):
            for by in range(int((miny+30)//2),int((maxy+30)//2)+1):
                for idx in buck.get((bx,by),[]):
                    px,py,w=people[idx]
                    if px<minx or px>maxx or py<miny or py>maxy: continue
                    t=0 if LL==0 else max(0,min(1,((px-A[0])*vx+(py-A[1])*vy)/LL))
                    if math.hypot(px-(A[0]+t*vx),py-(A[1]+t*vy))<=1.0:
                        out.append(idx)
        return out
    cand_people=[seg_people(i,j) for i,j,L in cand]
    cand_index={ (i,j):k for k,(i,j,L) in enumerate(cand) }
    selected=set()
    cover_count=[0]*len(people)
    covered=0.0
    def add_edge(k):
        nonlocal covered
        if k in selected: return
        selected.add(k)
        for idx in cand_people[k]:
            if cover_count[idx]==0: covered+=people[idx][2]
            cover_count[idx]+=1
    # Phase B1: peak backbone - MST + 2 nearest peak neighbours
    # MST over peaks
    inT=[False]*NP; inT[0]=True
    for _ in range(NP-1):
        best=None
        for i in range(NP):
            if inT[i]:
                for j in range(NP):
                    if not inT[j]:
                        L=dist(peaks[i],peaks[j])
                        if best is None or L<best[0]: best=(L,i,j)
        L,i,j=best; inT[j]=True
        k=cand_index.get((min(i,j),max(i,j)))
        if k is not None: add_edge(k)
    for i in range(NP):
        near=sorted((dist(peaks[i],peaks[j]),j) for j in range(NP) if j!=i)[:KNN]
        for L,j in near:
            k=cand_index.get((min(i,j),max(i,j)))
            if k is not None: add_edge(k)
    # Phase A: greedy coverage, growing only segments attached to the
    # existing network (loose track serves nobody in the scoring)
    in_network=set(range(NP))
    for k in selected:
        in_network.add(cand[k][0]); in_network.add(cand[k][1])
    while covered < total*COVT:
        best=None
        for k,(i,j,L) in enumerate(cand):
            if k in selected: continue
            if i not in in_network and j not in in_network: continue
            new=sum(people[idx][2] for idx in cand_people[k] if cover_count[idx]==0)
            if new<=0: continue
            score=new/(max(L,0.5)**ALPHA)
            if best is None or score>best[0]: best=(score,k,new)
        if best is None: break
        add_edge(best[1])
        in_network.add(cand[best[1]][0]); in_network.add(cand[best[1]][1])
    edges=[(cand[k][0],cand[k][1]) for k in sorted(selected)]
    # split at proper intersections
    def split_intersections(nodes,edges):
        nodes=list(nodes); edges=list(edges)
        # collect split points per edge
        splits={ei:[] for ei in range(len(edges))}
        for ei in range(len(edges)):
            a,b=edges[ei]; A,B=nodes[a],nodes[b]
            r=(B[0]-A[0],B[1]-A[1])
            for ej in range(ei+1,len(edges)):
                c,dd=edges[ej]
                if len({a,b,c,dd})<4: continue
                C,D=nodes[c],nodes[dd]; s=(D[0]-C[0],D[1]-C[1])
                den=r[0]*s[1]-r[1]*s[0]
                if abs(den)<1e-9: continue
                qp=(C[0]-A[0],C[1]-A[1])
                t=(qp[0]*s[1]-qp[1]*s[0])/den
                u=(qp[0]*r[1]-qp[1]*r[0])/den
                if 1e-6<t<1-1e-6 and 1e-6<u<1-1e-6:
                    pt=(A[0]+t*r[0],A[1]+t*r[1])
                    splits[ei].append((t,pt)); splits[ej].append((u,pt))
        # assign node ids for split points (dedupe by rounding)
        pt_id={}
        def node_for(pt):
            key=(round(pt[0],4),round(pt[1],4))
            if key not in pt_id:
                pt_id[key]=len(nodes); nodes.append(pt)
            return pt_id[key]
        new_edges=[]
        for ei,(a,b) in enumerate(edges):
            pts=sorted(splits[ei])
            chain=[a]+[node_for(pt) for t,pt in pts]+[b]
            for u,v in zip(chain,chain[1:]):
                if u!=v: new_edges.append((u,v))
        # dedupe
        seen=set(); out=[]
        for u,v in new_edges:
            key=(min(u,v),max(u,v))
            if key not in seen: seen.add(key); out.append(key)
        return nodes,out
    nodes,edges=split_intersections(nodes,edges)
    # ---- repair phase: add shortcut/cycle edges until detour & cut targets met ----
    for _repair_round in range(120):
        n=len(nodes)
        adj=[[] for _ in range(n)]
        for a,b in edges:
            w=dist(nodes[a],nodes[b]); adj[a].append((b,w)); adj[b].append((a,w))
        def dij_all(s):
            dd=[1e18]*n; dd[s]=0; pq=[(0,s)]
            while pq:
                du,u=heapq.heappop(pq)
                if du>dd[u]: continue
                for v,w in adj[u]:
                    if du+w<dd[v]: dd[v]=du+w; heapq.heappush(pq,(dd[v],v))
            return dd
        D=[dij_all(i) for i in range(NP)]
        ratios=[]; pair_list=[]
        for i in range(NP):
            for j in range(i+1,NP):
                sd=max(dist(peaks[i],peaks[j]),0.01)
                ratios.append(D[i][j]/sd); pair_list.append((i,j,sd))
        det=sum(ratios)/len(ratios) if max(ratios)<1e6 else 9.0
        # bridges + DFS tree for cut path sums
        adj2=[[] for _ in range(n)]
        for ei,(a,b) in enumerate(edges):
            adj2[a].append((b,ei)); adj2[b].append((a,ei))
        disc=[-1]*n; low=[0]*n; par=[-1]*n; par_node=[-1]*n; sub=[0]*n; timer=0
        bridge_cut=[0.0]*len(edges); comp=[-1]*n
        for s0 in range(n):
            if disc[s0]!=-1: continue
            stack=[(s0,0)]; comp[s0]=s0
            while stack:
                u,idx=stack[-1]
                if idx==0:
                    disc[u]=low[u]=timer; timer+=1; sub[u]=1 if u<NP else 0
                if idx<len(adj2[u]):
                    v,ei=adj2[u][idx]; stack[-1]=(u,idx+1)
                    if ei==par[u]: continue
                    if disc[v]!=-1: low[u]=min(low[u],disc[v])
                    else:
                        par[v]=ei; par_node[v]=u; comp[v]=comp[u]; stack.append((v,0))
                else:
                    stack.pop()
                    if stack:
                        p=stack[-1][0]; sub[p]+=sub[u]; low[p]=min(low[p],low[u])
                        if low[u]>disc[p] and 0<sub[u]<NP:
                            bridge_cut[par[u]]=dist(nodes[p],nodes[u])
        track=sum(dist(nodes[a],nodes[b]) for a,b in edges)
        cut_km=sum(bridge_cut); cut=cut_km/track if track else 1.0
        if det<=DETT and cut<=CUTT:
            break
        # prefix bridge-cut sums from root, depth
        depth=[0]*n; pref=[0.0]*n; order=sorted(range(n),key=lambda x:disc[x])
        for u in order:
            if par_node[u]!=-1:
                depth[u]=depth[par_node[u]]+1
                pref[u]=pref[par_node[u]]+bridge_cut[par[u]]
        def path_cut(u,v):
            if comp[u]!=comp[v]: return cut_km  # connecting components
            s=0.0
            while depth[u]>depth[v]:
                s+=bridge_cut[par[u]]; u=par_node[u]
            while depth[v]>depth[u]:
                s+=bridge_cut[par[v]]; v=par_node[v]
            while u!=v:
                s+=bridge_cut[par[u]]+bridge_cut[par[v]]
                u=par_node[u]; v=par_node[v]
            return s
        existing=set((min(a,b),max(a,b)) for a,b in edges)
        # candidate shortlist: kNN nodes + worst peak pairs
        cand_set=set()
        active=[i for i in range(n) if comp[i]==comp[0]]
        for i in active:
            near=sorted((dist(nodes[i],nodes[j]),j) for j in active if j!=i)[:8]
            for L,j in near:
                if L<=12: cand_set.add((min(i,j),max(i,j)))
        worst=sorted(zip(ratios,pair_list),reverse=True)[:60]
        for r,(i,j,sd) in worst:
            cand_set.add((min(i,j),max(i,j)))
        det_gap=max(sum(ratios)-DETT*len(ratios),0.0)
        cut_gap_km=max(cut_km-CUTT*track,0.0)
        best=None
        try:
            import numpy as _np
            _D=_np.array(D); _pi=_np.array([p[0] for p in pair_list]); _pj=_np.array([p[1] for p in pair_list]); _sd=_np.array([p[2] for p in pair_list]); _cur=_D[_pi,_pj]
        except Exception:
            _np=None
        for (u,v) in cand_set:
            if (u,v) in existing: continue
            L=dist(nodes[u],nodes[v])
            if L<0.05: continue
            if _np is not None:
                alt=_np.minimum(_D[_pi,u]+L+_D[_pj,v], _D[_pi,v]+L+_D[_pj,u])
                red=float(_np.sum(_np.maximum(_cur-alt,0.0)/_sd))
            else:
                red=0.0
                for idx,(i,j,sd) in enumerate(pair_list):
                    cur=D[i][j]
                    alt=min(D[i][u]+L+D[j][v], D[i][v]+L+D[j][u])
                    if alt<cur:
                        red+=(cur-alt)/sd
            pc=path_cut(u,v)
            benefit=0.0
            if det_gap>0: benefit+=min(red,det_gap)/det_gap
            if cut_gap_km>0: benefit+=min(pc,cut_gap_km)/cut_gap_km
            if comp[u]!=comp[v]: benefit+=2.0
            score=benefit/max(L,0.5)
            if best is None or score>best[0]: best=(score,u,v,red,pc)
        if best is None or best[0]<=0:
            break
        edges.append((best[1],best[2]))
    nodes,edges=split_intersections(nodes,edges)
    n=len(nodes)
    # prune phase with metrics on split graph
    # coverage per edge (recompute)
    # rebuild buckets already; seg_people uses nodes global - redefine inline
    def seg_people2(a,b):
        A,B=nodes[a],nodes[b]; out=[]
        minx,maxx=min(A[0],B[0])-1,max(A[0],B[0])+1
        miny,maxy=min(A[1],B[1])-1,max(A[1],B[1])+1
        vx,vy=B[0]-A[0],B[1]-A[1]; LL=vx*vx+vy*vy
        for bx in range(int((minx+30)//2),int((maxx+30)//2)+1):
            for by in range(int((miny+30)//2),int((maxy+30)//2)+1):
                for idx in buck.get((bx,by),[]):
                    px,py,w=people[idx]
                    if px<minx or px>maxx or py<miny or py>maxy: continue
                    t=0 if LL==0 else max(0,min(1,((px-A[0])*vx+(py-A[1])*vy)/LL))
                    if math.hypot(px-(A[0]+t*vx),py-(A[1]+t*vy))<=1.0:
                        out.append(idx)
        return out
    edge_people=[seg_people2(a,b) for a,b in edges]
    cover_count=[0]*len(people)
    for lst in edge_people:
        for idx in lst: cover_count[idx]+=1
    covered=sum(people[i][2] for i in range(len(people)) if cover_count[i]>0)
    def graph_metrics(es):
        adj=[[] for _ in range(n)]
        for a,b in es:
            w=dist(nodes[a],nodes[b]); adj[a].append((b,w)); adj[b].append((a,w))
        def dij(s):
            dd=[1e18]*n; dd[s]=0; pq=[(0,s)]
            while pq:
                du,u=heapq.heappop(pq)
                if du>dd[u]: continue
                for v,w in adj[u]:
                    if du+w<dd[v]: dd[v]=du+w; heapq.heappush(pq,(dd[v],v))
            return dd
        D=[dij(i) for i in range(NP)]; ratios=[]
        for i in range(NP):
            for j in range(i+1,NP):
                ratios.append(D[i][j]/max(dist(peaks[i],peaks[j]),0.01))
        if max(ratios)>10: return 9.0,1.0
        adj2=[[] for _ in range(n)]
        for ei,(a,b) in enumerate(es):
            adj2[a].append((b,ei)); adj2[b].append((a,ei))
        disc=[-1]*n; low=[0]*n; par=[-1]*n; sub=[0]*n; timer=0; cut=0.0
        track=sum(dist(nodes[a],nodes[b]) for a,b in es)
        for s in range(n):
            if disc[s]!=-1: continue
            stack=[(s,0)]
            while stack:
                u,idx=stack[-1]
                if idx==0:
                    disc[u]=low[u]=timer; timer+=1; sub[u]=1 if u<NP else 0
                if idx<len(adj2[u]):
                    v,ei=adj2[u][idx]; stack[-1]=(u,idx+1)
                    if ei==par[u]: continue
                    if disc[v]!=-1: low[u]=min(low[u],disc[v])
                    else: par[v]=ei; stack.append((v,0))
                else:
                    stack.pop()
                    if stack:
                        p=stack[-1][0]; sub[p]+=sub[u]; low[p]=min(low[p],low[u])
                        if low[u]>disc[p] and 0<sub[u]<NP:
                            cut+=dist(nodes[p],nodes[u])
        return sum(ratios)/len(ratios), (cut/track if track else 1.0)
    alive=[True]*len(edges)
    det,cut=graph_metrics(edges)
    # if detour/cut fail, we still prune only edges that don't worsen beyond current? prune requires targets; if initial fails, skip prune
    for _ in range(len(edges)):
        cands=[]
        for ei,(a,b) in enumerate(edges):
            if not alive[ei]: continue
            loss=sum(people[i][2] for i in edge_people[ei] if cover_count[i]==1)
            if covered-loss < total*COVT: continue
            cands.append((loss/max(dist(nodes[a],nodes[b]),0.01),ei,loss))
        cands.sort(); removed=False
        for _,ei,loss in cands[:60]:
            trial=[edges[i] for i in range(len(edges)) if alive[i] and i!=ei]
            # removal must not strand any remaining track off the peak network
            _adj={}
            for a,b in trial:
                _adj.setdefault(a,[]).append(b); _adj.setdefault(b,[]).append(a)
            _seen={0}; _stack=[0]
            while _stack:
                u=_stack.pop()
                for v in _adj.get(u,[]):
                    if v not in _seen: _seen.add(v); _stack.append(v)
            if any(a not in _seen for a,b in trial): continue
            d2,c2=graph_metrics(trial)
            if d2<=DETT and c2<=CUTT:
                alive[ei]=False; covered-=loss
                for i in edge_people[ei]: cover_count[i]-=1
                removed=True; break
        if not removed: break
    edges=[edges[i] for i in range(len(edges)) if alive[i]]
    # keep only the component joining the peaks; loose track serves nobody
    _adj={}
    for a,b in edges:
        _adj.setdefault(a,[]).append(b); _adj.setdefault(b,[]).append(a)
    _seen={0}; _stack=[0]
    while _stack:
        u=_stack.pop()
        for v in _adj.get(u,[]):
            if v not in _seen: _seen.add(v); _stack.append(v)
    edges=[e for e in edges if e[0] in _seen]
    # recompute coverage on the kept component only
    _cc=[0]*len(people)
    for a,b in edges:
        for idx in seg_people2(a,b): _cc[idx]+=1
    covered=sum(people[i][2] for i in range(len(people)) if _cc[i]>0)
    det_f,cut_f=graph_metrics(edges)
    track=sum(dist(nodes[a],nodes[b]) for a,b in edges)
    return nodes,edges,track,covered/total,det_f,cut_f

# (spacing, density threshold, coverage target, detour target, cut target,
#  max candidate edge, grid offset x, grid offset y, greedy exponent, peak neighbours)
# Targets leave a margin against every practice city's real railway
# (coverage <=0.749, detour >=1.359, cut >=0.050) because the final cities
# and which peaks count are unknown. Several grid placements are tried and
# the shortest network meeting all targets wins; that choice is made from
# the input city alone, with no stored networks or place lists.
CONFIGS=[
    (1.0,0.0012,0.76,1.30,0.04,9.0,0.0,0.0,1.0,1),
    (0.8,0.0012,0.76,1.30,0.04,9.0,0.0,0.0,1.0,1),
    (1.0,0.0012,0.76,1.30,0.04,9.0,0.5,0.5,1.0,1),
    (0.9,0.0012,0.76,1.30,0.04,9.0,0.25,0.25,1.0,1),
    (1.2,0.0012,0.76,1.30,0.04,9.0,0.0,0.0,1.0,1),
    (1.0,0.0012,0.76,1.30,0.04,9.0,0.5,0.0,1.0,1),
    (1.0,0.0012,0.76,1.30,0.04,9.0,0.0,0.5,1.0,1),
    (0.8,0.0012,0.76,1.30,0.04,9.0,0.4,0.4,1.0,1),
    (1.0,0.0012,0.75,1.31,0.042,9.0,0.0,0.0,1.0,1),
    (0.9,0.0012,0.75,1.31,0.042,9.0,0.45,0.45,1.0,1),
    (1.1,0.0012,0.76,1.30,0.04,9.0,0.55,0.0,1.0,1),
    (0.9,0.0012,0.76,1.30,0.04,9.0,0.0,0.45,1.0,1),
]

def main():
    d=json.load(open(sys.argv[1]))
    people=[tuple(p) for p in d['people']]; peaks=[tuple(p) for p in d['peaks']]
    NP=len(peaks)
    best=None
    for cfg in CONFIGS:
        nodes,edges,track,cov,det,cut=build(people,peaks,cfg)
        # common safety bar for every config, whatever targets it built to
        feasible = cov>=0.75 and det<=1.315 and cut<=0.043
        penalty=(max(0.0,0.75-cov)*4.0+max(0.0,det-1.315)+max(0.0,cut-0.043)*4.0)
        key=(0,track) if feasible else (1,penalty*10000.0+track)
        if best is None or key<best[0]:
            best=(key,nodes,edges)
    _,nodes,edges=best
    # drop unused nodes, remap, peaks keep exact coordinates
    used=sorted(set(range(NP))|{i for e in edges for i in e})
    remap={old:new for new,old in enumerate(used)}
    out_nodes=[list(nodes[i]) for i in used]
    out_links=[[remap[a],remap[b]] for a,b in edges]
    out_peaks=[remap[i] for i in range(NP)]
    json.dump({"nodes":out_nodes,"links":out_links,"peaks":out_peaks},open(sys.argv[2],'w'))

if __name__=='__main__': main()
