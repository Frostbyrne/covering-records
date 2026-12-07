// idls.c — weighted tabu local search for identifying (id), locating-dominating (ld) and local
// identifying (lid) codes of fixed size M in the hypercube Q_n.
// Violations: undominated vertices, and pairs (u,v) whose traces I(u)=N[u]∩C coincide where the
// variant requires them to differ (id: all pairs; ld: non-codeword pairs; lid: adjacent pairs).
// Two traces can only coincide if d(u,v) <= 2, so only such pairs are tracked. Traces are compared
// through 64-bit XOR hashes; the final code is checked exactly before it is written.
// usage: idls KIND n M seed seconds outfile
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <sys/time.h>
static double now(void){struct timeval tv;gettimeofday(&tv,0);return tv.tv_sec+tv.tv_usec*1e-6;}
static uint64_t rs; static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static int n, M, kind; static uint32_t N;
static uint8_t *inC; static uint64_t *key, *H; static int *dom; static int64_t *w; // dom = |N[v]∩C|
static uint32_t *pu,*pv; static int64_t npairs; static int64_t *pw; // tracked pairs and their weights
static int32_t *pstart; static int32_t *plist; // pairs incident to each vertex
static int64_t *vw; // weight of undominated vertex
static int pair_viol(int64_t p){ uint32_t u=pu[p],v=pv[p];
  if(kind==1 && (inC[u]||inC[v])) return 0;   // ld: only non-codewords
  return dom[u]>0 && dom[v]>0 && H[u]==H[v]; }  // (if one is undominated it's counted separately)
static int vert_viol(uint32_t v){ if(kind==1 && inC[v]) return 0; return dom[v]==0; }
// weighted violation contributed by vertex set touched by flipping x: recompute over N[x] vertices and their pairs
static uint32_t touched[64]; static int nt;
static int64_t local_cost(uint32_t x){
  // vertices whose trace/status changes when x flips: N[x]
  int64_t c=0; nt=0; touched[nt++]=x; for(int i=0;i<n;i++) touched[nt++]=x^(1u<<i);
  for(int a=0;a<nt;a++){ uint32_t v=touched[a]; c+=vw[v]*vert_viol(v);
    for(int k=pstart[v];k<pstart[v+1];k++){ int64_t p=plist[k];
      // avoid double counting pairs with both ends touched: count pair only from its smaller touched end index
      uint32_t o = pu[p]==v? pv[p] : pu[p]; int dup=0; for(int b=0;b<a;b++) if(touched[b]==o){dup=1;break;}
      if(!dup) c+=pw[p]*pair_viol(p); } }
  return c;
}
static void flip(uint32_t x){
  int add = !inC[x]; inC[x]=add;
  uint32_t v=x; H[v]^=key[x]; dom[v]+= add?1:-1;
  for(int i=0;i<n;i++){ v=x^(1u<<i); H[v]^=key[x]; dom[v]+= add?1:-1; }
}
static int64_t total_viol(int64_t *cnt){ int64_t c=0,k=0; for(uint32_t v=0;v<N;v++) if(vert_viol(v)){c+=vw[v];k++;} for(int64_t p=0;p<npairs;p++) if(pair_viol(p)){c+=pw[p];k++;} if(cnt)*cnt=k; return c; }
static int exact_ok(void){
  // exact check with explicit traces (bitmask over closed nbhd positions mapped to vertex ids)
  for(uint32_t v=0;v<N;v++) if(vert_viol(v)) return 0;
  for(int64_t p=0;p<npairs;p++){ uint32_t u=pu[p],v=pv[p]; if(kind==1 && (inC[u]||inC[v])) continue;
    // compare sets N[u]∩C and N[v]∩C exactly
    uint32_t A[32],B[32]; int na=0,nb=0; if(inC[u])A[na++]=u; for(int i=0;i<n;i++) if(inC[u^(1u<<i)]) A[na++]=u^(1u<<i);
    if(inC[v])B[nb++]=v; for(int i=0;i<n;i++) if(inC[v^(1u<<i)]) B[nb++]=v^(1u<<i);
    if(na!=nb) continue; int same=1; for(int a=0;a<na && same;a++){ int f=0; for(int b=0;b<nb;b++) if(A[a]==B[b]){f=1;break;} if(!f) same=0; }
    if(same) return 0; }
  return 1;
}
int main(int argc,char**argv){
  if(argc<7){fprintf(stderr,"usage: idls KIND(id|ld|lid) n M seed seconds outfile\n");return 1;}
  kind = !strcmp(argv[1],"id")?0: !strcmp(argv[1],"ld")?1:2;
  n=atoi(argv[2]); M=atoi(argv[3]); rs=strtoull(argv[4],0,10)*0x9E3779B97F4A7C15ULL+5; double tl=atof(argv[5]);
  N=1u<<n;
  inC=calloc(N,1); key=malloc(N*8); H=calloc(N,8); dom=calloc(N,sizeof(int)); vw=malloc(N*8);
  for(uint32_t v=0;v<N;v++){ key[v]=rnd()|1; vw[v]=1; }
  // pairs: lid -> adjacent; id/ld -> distance 1 or 2
  int64_t cap = (int64_t)N*(n + (kind==2?0:n*(n-1)/2))/2 + 16;
  pu=malloc(cap*4); pv=malloc(cap*4); npairs=0;
  for(uint32_t u=0;u<N;u++){
    for(int i=0;i<n;i++){ uint32_t v=u^(1u<<i); if(v>u){pu[npairs]=u;pv[npairs]=v;npairs++;} }
    if(kind!=2) for(int i=0;i<n;i++) for(int j=i+1;j<n;j++){ uint32_t v=u^(1u<<i)^(1u<<j); if(v>u){pu[npairs]=u;pv[npairs]=v;npairs++;} }
  }
  pw=malloc(npairs*8); for(int64_t p=0;p<npairs;p++) pw[p]=1;
  pstart=calloc(N+1,sizeof(int32_t)); for(int64_t p=0;p<npairs;p++){ pstart[pu[p]+1]++; pstart[pv[p]+1]++; }
  for(uint32_t v=0;v<N;v++) pstart[v+1]+=pstart[v];
  plist=malloc(sizeof(int32_t)*2*npairs); int32_t *fill=calloc(N,sizeof(int32_t));
  for(int64_t p=0;p<npairs;p++){ plist[pstart[pu[p]]+fill[pu[p]]++]=p; plist[pstart[pv[p]]+fill[pv[p]]++]=p; }
  // random initial code
  uint32_t *code=malloc(M*4); for(int i=0;i<M;i++){ uint32_t x; do x=rnd()%N; while(inC[x]); flip(x); code[i]=x; }
  int64_t *tabu=calloc(N,8); int64_t it=0; int64_t cnt; int64_t cur=total_viol(&cnt), bestcnt=cnt; double t0=now();
  int tt = 3 + M/10;
  while(cnt>0 && now()-t0<tl){
    it++;
    // pick a random violated item to fix
    uint32_t cands[64]; int nc=0;
    // sample a violation: try random vertices/pairs until one is violated
    for(int tries=0;tries<200 && nc==0;tries++){
      if(rnd()&1){ uint32_t v=rnd()%N; if(vert_viol(v)){ cands[nc++]=v; for(int i=0;i<n;i++) cands[nc++]=v^(1u<<i); } }
      else { int64_t p=rnd()%npairs; if(pair_viol(p)){ uint32_t u=pu[p],v=pv[p];
          // flipping any vertex in N[u] xor N[v] changes exactly one of the traces
          uint32_t Au[32],Bv[32]; Au[0]=u; Bv[0]=v; for(int i=0;i<n;i++){Au[i+1]=u^(1u<<i); Bv[i+1]=v^(1u<<i);}
          for(int a=0;a<=n;a++){ int f=0; for(int b=0;b<=n;b++) if(Au[a]==Bv[b]){f=1;break;} if(!f) cands[nc++]=Au[a]; }
          for(int b=0;b<=n;b++){ int f=0; for(int a=0;a<=n;a++) if(Bv[b]==Au[a]){f=1;break;} if(!f && nc<64) cands[nc++]=Bv[b]; }
          if(kind==1){ if(!inC[u] && nc<64) cands[nc++]=u; if(!inC[v] && nc<64) cands[nc++]=v; } } }
    }
    if(nc==0){ // fall back to full scan
      cur=total_viol(&cnt); if(cnt==0) break; continue; }
    // best swap: add one candidate non-codeword a, remove one codeword b (sampled), minimizing weighted cost
    int64_t best=INT64_MAX; uint32_t ba=0,bb=0; int bi=-1;
    for(int ca=0;ca<nc;ca++){ uint32_t a=cands[ca]; if(inC[a]) continue; if(it-tabu[a]<tt) continue;
      int64_t before_a=local_cost(a); flip(a); int64_t after_a=local_cost(a); int64_t da=after_a-before_a;
      for(int s=0;s<24;s++){ int idx=rnd()%M; uint32_t b=code[idx]; if(b==a) continue; if(it-tabu[b]<tt) continue;
        int64_t bb0=local_cost(b); flip(b); int64_t bb1=local_cost(b); flip(b);
        int64_t d=da+bb1-bb0 + (int64_t)(rnd()%2);
        if(d<best){best=d;ba=a;bb=b;bi=idx;} }
      flip(a); }
    if(bi<0) continue;
    flip(ba); flip(bb); code[bi]=ba; tabu[ba]=it; tabu[bb]=it;
    // reweight: bump weights of currently violated items near the move
    if((it&63)==0){ for(uint32_t v=0;v<N;v++) if(vert_viol(v)) vw[v]++; for(int64_t p=0;p<npairs;p++) if(pair_viol(p)) pw[p]++; cur=total_viol(&cnt); if(cnt<bestcnt){bestcnt=cnt; fprintf(stderr,"it %lld viol %lld t=%.0f\n",(long long)it,(long long)cnt,now()-t0);} }
  }
  total_viol(&cnt);
  if(cnt==0 && exact_ok()){ FILE*f=fopen(argv[6],"w"); for(uint32_t v=0;v<N;v++) if(inC[v]) fprintf(f,"%u\n",v); fclose(f);
    printf("FOUND %s n=%d M=%d it=%lld t=%.1f\n",argv[1],n,M,(long long)it,now()-t0); return 0; }
  printf("FAIL %s n=%d M=%d best_viol=%lld it=%lld t=%.1f\n",argv[1],n,M,(long long)bestcnt,(long long)it,now()-t0); return 2;
}
