// idls.c — weighted tabu local search for identifying (id), locating-dominating (ld) and local
// identifying (lid) codes of fixed size M in the hypercube Q_n.
// Violations: undominated vertices, and pairs (u,v) whose traces I(u)=N[u]∩C coincide where the
// variant requires them to differ (id: all pairs; ld: non-codeword pairs; lid: adjacent pairs).
// Two traces can only coincide if d(u,v) <= 2, so only such pairs are tracked. Traces are compared
// through 64-bit XOR hashes; the final code is checked exactly before it is written.
// usage: idlsr KIND n r M seed seconds outfile   (radius-r version: traces I_r(u)=B_r(u)∩C)
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <sys/time.h>
static double now(void){struct timeval tv;gettimeofday(&tv,0);return tv.tv_sec+tv.tv_usec*1e-6;}
static uint64_t rs; static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static int n, M, kind, r; static uint32_t N; static uint32_t *ball; static int nb; // ball offsets (masks of weight<=r)
static uint8_t *inC; static uint64_t *key, *H; static int *dom; static int64_t *w; // dom = |N[v]∩C|
static uint32_t *pu,*pv; static int64_t npairs; static int64_t *pw; // tracked pairs and their weights
static int32_t *pstart; static int32_t *plist; // pairs incident to each vertex
static int64_t *vw; // weight of undominated vertex
static int pair_viol(int64_t p){ uint32_t u=pu[p],v=pv[p];
  if(kind==1 && (inC[u]||inC[v])) return 0;   // ld: only non-codewords
  return dom[u]>0 && dom[v]>0 && H[u]==H[v]; }  // (if one is undominated it's counted separately)
static int vert_viol(uint32_t v){ if(kind==1 && inC[v]) return 0; return dom[v]==0; }
// weighted violation contributed by vertex set touched by flipping x: recompute over N[x] vertices and their pairs
static uint32_t *touched; static int nt;
static int64_t local_cost(uint32_t x){
  // vertices whose trace/status changes when x flips: N[x]
  int64_t c=0; nt=0; for(int k=0;k<nb;k++) touched[nt++]=x^ball[k];
  for(int a=0;a<nt;a++){ uint32_t v=touched[a]; c+=vw[v]*vert_viol(v);
    for(int k=pstart[v];k<pstart[v+1];k++){ int64_t p=plist[k];
      // avoid double counting pairs with both ends touched: count pair only from its smaller touched end index
      uint32_t o = pu[p]==v? pv[p] : pu[p]; int dup=0; for(int b=0;b<a;b++) if(touched[b]==o){dup=1;break;}
      if(!dup) c+=pw[p]*pair_viol(p); } }
  return c;
}
static void flip(uint32_t x){
  int add = !inC[x]; inC[x]=add;
  for(int k=0;k<nb;k++){ uint32_t v=x^ball[k]; H[v]^=key[x]; dom[v]+= add?1:-1; }
}
static int64_t total_viol(int64_t *cnt){ int64_t c=0,k=0; for(uint32_t v=0;v<N;v++) if(vert_viol(v)){c+=vw[v];k++;} for(int64_t p=0;p<npairs;p++) if(pair_viol(p)){c+=pw[p];k++;} if(cnt)*cnt=k; return c; }
static int exact_ok(void){
  // exact check with explicit traces (bitmask over closed nbhd positions mapped to vertex ids)
  for(uint32_t v=0;v<N;v++) if(vert_viol(v)) return 0;
  for(int64_t p=0;p<npairs;p++){ uint32_t u=pu[p],v=pv[p]; if(kind==1 && (inC[u]||inC[v])) continue;
    // compare sets N[u]∩C and N[v]∩C exactly
    static uint32_t *A=NULL,*B=NULL; if(!A){A=malloc(4*nb);B=malloc(4*nb);} int na=0,nbb=0;
    for(int k=0;k<nb;k++){ if(inC[u^ball[k]]) A[na++]=u^ball[k]; if(inC[v^ball[k]]) B[nbb++]=v^ball[k]; }
    if(na!=nbb) continue; int same=1; for(int a=0;a<na && same;a++){ int f=0; for(int b=0;b<nbb;b++) if(A[a]==B[b]){f=1;break;} if(!f) same=0; }
    if(same) return 0; }
  return 1;
}
int main(int argc,char**argv){
  if(argc<8){fprintf(stderr,"usage: idlsr KIND(id|ld|lid) n r M seed seconds outfile\n");return 1;}
  kind = !strcmp(argv[1],"id")?0: !strcmp(argv[1],"ld")?1:2;
  n=atoi(argv[2]); r=atoi(argv[3]); M=atoi(argv[4]); rs=strtoull(argv[5],0,10)*0x9E3779B97F4A7C15ULL+5; double tl=atof(argv[6]);
  N=1u<<n;
  ball=malloc(4*N); nb=0; for(uint32_t m=0;m<N;m++) if(__builtin_popcount(m)<=r) ball[nb++]=m; touched=malloc(4*nb);
  inC=calloc(N,1); key=malloc(N*8); H=calloc(N,8); dom=calloc(N,sizeof(int)); vw=malloc(N*8);
  for(uint32_t v=0;v<N;v++){ key[v]=rnd()|1; vw[v]=1; }
  // pairs: lid -> adjacent; id/ld -> distance 1 or 2
  int64_t per=0; for(uint32_t m=1;m<N;m++){ int w=__builtin_popcount(m); if(kind==2? w==1 : w<=2*r) per++; }
  int64_t cap=(int64_t)N*per/2+16; pu=malloc(cap*4); pv=malloc(cap*4); npairs=0;
  for(uint32_t u=0;u<N;u++) for(uint32_t m=1;m<N;m++){ int w=__builtin_popcount(m); if(kind==2? w!=1 : w>2*r) continue; uint32_t v=u^m; if(v>u){pu[npairs]=u;pv[npairs]=v;npairs++;} }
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
    static uint32_t *cands=NULL; if(!cands) cands=malloc(4*(2*nb+4)); int nc=0;
    // sample a violation: try random vertices/pairs until one is violated
    for(int tries=0;tries<200 && nc==0;tries++){
      if(rnd()&1){ uint32_t v=rnd()%N; if(vert_viol(v)){ for(int k=0;k<nb;k++) cands[nc++]=v^ball[k]; } }
      else { int64_t p=rnd()%npairs; if(pair_viol(p)){ uint32_t u=pu[p],v=pv[p];
          // flipping any vertex in N[u] xor N[v] changes exactly one of the traces
          for(int k=0;k<nb;k++){ uint32_t a=u^ball[k]; if(__builtin_popcount(a^v)>r) cands[nc++]=a; uint32_t b=v^ball[k]; if(__builtin_popcount(b^u)>r) cands[nc++]=b; }
          if(kind==1){ if(!inC[u]) cands[nc++]=u; if(!inC[v]) cands[nc++]=v; } } }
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
  if(cnt==0 && exact_ok()){ FILE*f=fopen(argv[7],"w"); for(uint32_t v=0;v<N;v++) if(inC[v]) fprintf(f,"%u\n",v); fclose(f);
    printf("FOUND %s n=%d r=%d M=%d it=%lld t=%.1f\n",argv[1],n,r,M,(long long)it,now()-t0); return 0; }
  printf("FAIL %s n=%d r=%d M=%d best_viol=%lld it=%lld t=%.1f\n",argv[1],n,r,M,(long long)bestcnt,(long long)it,now()-t0); return 2;
}
