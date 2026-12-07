// porb.c — permutation codes invariant under a group of isometries x -> a x b^{-1}.
// For random small groups G (given by random generator pairs), compute G-orbits on S_n,
// keep orbits with internal minimum distance >= d, build the conflict graph between
// admissible orbits, and solve max-weight independent set (weights = orbit sizes) by
// iterated local search. Keeps the best code found.
// usage: porb n d seed seconds outfile [maxG]
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <sys/time.h>
static double now(void){struct timeval tv;gettimeofday(&tv,0);return tv.tv_sec+tv.tv_usec*1e-6;}
static uint64_t rs; static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static int n,d; static int64_t NF; static int64_t fact[16];
static inline int64_t rank_of(const uint8_t*p){ int64_t r=0; uint16_t used=0;
  for(int i=0;i<n;i++){ int c=__builtin_popcount(used & ((1u<<p[i])-1)); r += (int64_t)(p[i]-c)*fact[n-1-i]; used|=1u<<p[i]; } return r; }
static inline void unrank(int64_t r, uint8_t*p){ uint16_t used=0;
  for(int i=0;i<n;i++){ int64_t f=fact[n-1-i]; int k=r/f; r%=f; for(int v=0;v<n;v++) if(!(used>>v&1)){ if(k==0){p[i]=v;used|=1u<<v;break;} k--; } } }
static int ham(const uint8_t*a,const uint8_t*b){int c=0;for(int i=0;i<n;i++)c+=a[i]!=b[i];return c;}
static void compose(const uint8_t*a,const uint8_t*b,uint8_t*out){ for(int i=0;i<n;i++) out[i]=a[b[i]]; } // (a∘b)(i)=a(b(i))
static void inverse(const uint8_t*a,uint8_t*out){ for(int i=0;i<n;i++) out[a[i]]=i; }
static void randperm(uint8_t*p){ for(int i=0;i<n;i++)p[i]=i; for(int i=n-1;i>0;i--){int j=rnd()%(i+1);uint8_t t=p[i];p[i]=p[j];p[j]=t;} }
// random permutation of a prescribed cycle type chosen at random
static void randgen(uint8_t*p){
  // choose order type: product of disjoint cycles of a common length L (semiregular-ish) or random
  int mode=rnd()%3;
  if(mode==0){ randperm(p); return; }
  int divs[16],nd2=0; for(int L=2;L<=n;L++) nd2+=0, divs[nd2++]=L;
  int L=divs[rnd()%nd2]; int cyc = n/L; if(mode==2 && cyc>1) cyc = 1+rnd()%cyc;
  uint8_t pts[16]; randperm(pts); for(int i=0;i<n;i++) p[i]=i;
  for(int c=0;c<cyc;c++){ for(int j=0;j<L;j++){ p[pts[c*L+j]] = pts[c*L+(j+1)%L]; } }
}
static int32_t *orb; static int64_t *orbrep; static int32_t *orbsz; static int norb;
static uint8_t (*C)[16]; static int nc; // connection set
// MWIS data
static int *adjstart,*adj; static int *wt; static int na; static int *ids; // admissible orbits

#define BW 4
typedef struct { uint64_t w[BW]; } bs_t;
static bs_t nonadj[256]; static int *ewt; static int ena; static int64_t ebest; static bs_t ebestset; static int64_t enodes;
static int64_t setsum(const bs_t*P){ int64_t s=0; for(int k=0;k<BW;k++){ uint64_t x=P->w[k]; while(x){ int b=__builtin_ctzll(x); x&=x-1; s+=ewt[k*64+b]; } } return s; }
static void bb(bs_t P, int64_t cur, bs_t S){
  enodes++; if(enodes>20000000) return;
  if(cur>ebest){ ebest=cur; ebestset=S; }
  int64_t rem=setsum(&P); if(cur+rem<=ebest) return;
  // pick max weight vertex in P
  int bv=-1; int bw=-1;
  for(int k=0;k<BW;k++){ uint64_t x=P.w[k]; while(x){ int b=__builtin_ctzll(x); x&=x-1; int v=k*64+b; if(ewt[v]>bw){bw=ewt[v];bv=v;} } }
  if(bv<0) return;
  bs_t P1, S1=S; for(int k=0;k<BW;k++) P1.w[k]=P.w[k]&nonadj[bv].w[k]; S1.w[bv/64]|=1ULL<<(bv%64);
  P1.w[bv/64]&=~(1ULL<<(bv%64));
  bb(P1,cur+ewt[bv],S1);
  P.w[bv/64]&=~(1ULL<<(bv%64));
  bb(P,cur,S);
}
int main(int argc,char**argv){
  if(argc<6){fprintf(stderr,"usage: porb n d seed seconds outfile [maxG]\n");return 1;}
  n=atoi(argv[1]); d=atoi(argv[2]); rs=strtoull(argv[3],0,10)*0x9E3779B97F4A7C15ULL+3; double tl=atof(argv[4]);
  int maxG = argc>6? atoi(argv[6]) : 2000; int minG = argc>7? atoi(argv[7]) : 1;
  fact[0]=1; for(int i=1;i<=n;i++) fact[i]=fact[i-1]*i; NF=fact[n];
  uint8_t id[16]; for(int i=0;i<n;i++) id[i]=i;
  C=malloc(sizeof(*C)*400000); nc=0; uint8_t p[16];
  for(int64_t r=1;r<NF;r++){ unrank(r,p); if(ham(p,id)<d){ memcpy(C[nc++],p,16);} }
  orb=malloc(NF*4); orbrep=malloc(NF*8); orbsz=malloc(NF*4);
  int64_t *queue=malloc(NF*8);
  int64_t best=0; double t0=now(); int trial=0;
  uint8_t *bestcode=NULL; int64_t bestcnt=0;
  while(now()-t0<tl){
    trial++;
    // generators: 1-2 pairs (a,b); action x -> a x b^{-1}
    int ng=1+rnd()%3; uint8_t A[3][16],Bi[3][16];
    for(int g=0;g<ng;g++){ uint8_t b[16]; int t=rnd()%4;
      if(t==0){ randgen(A[g]); memcpy(b,id,16); }          // left only
      else if(t==1){ memcpy(A[g],id,16); randgen(b); }     // right only
      else if(t==2){ randgen(A[g]); memcpy(b,A[g],16); }    // conjugation
      else { randgen(A[g]); randgen(b); }
      inverse(b,Bi[g]); }
    // quick group-size filter: orbit of the identity
    if(minG>1){ int64_t qh=0,qt=0; static int64_t *seen=NULL; static int32_t *mark=NULL; static int32_t stamp=0;
      if(!mark){ mark=calloc(NF,4); seen=malloc(sizeof(int64_t)*(maxG+16)); } stamp++;
      int64_t r0=rank_of(id); seen[qt++]=r0; mark[r0]=stamp; int over=0;
      while(qh<qt && !over){ int64_t x=seen[qh++]; uint8_t xp[16],t1[16],t2[16]; unrank(x,xp);
        for(int g=0;g<ng;g++){ compose(A[g],xp,t1); compose(t1,Bi[g],t2); int64_t y=rank_of(t2); if(mark[y]!=stamp){ mark[y]=stamp; if(qt>=maxG){over=1;break;} seen[qt++]=y; } } }
      if(over || qt<minG) continue; }
    // orbits
    for(int64_t i=0;i<NF;i++) orb[i]=-1;
    norb=0; int bad=0;
    for(int64_t s=0;s<NF && !bad;s++){ if(orb[s]>=0) continue;
      int64_t qh=0,qt=0; queue[qt++]=s; orb[s]=norb;
      while(qh<qt){ int64_t x=queue[qh++]; uint8_t xp[16],t1[16],t2[16]; unrank(x,xp);
        for(int g=0;g<ng;g++){ compose(A[g],xp,t1); compose(t1,Bi[g],t2); int64_t y=rank_of(t2); if(orb[y]<0){orb[y]=norb; queue[qt++]=y; if(qt>maxG){bad=1;break;}} }
        if(bad)break; }
      orbrep[norb]=s; orbsz[norb]=qt; norb++; }
    if(bad) continue;
    // admissible orbits: rep vs all orbit members: an orbit is admissible iff no neighbour of rep lies in the same orbit
    ids=malloc(sizeof(int)*norb); int *idx=malloc(sizeof(int)*norb); na=0;
    for(int o=0;o<norb;o++){ idx[o]=-1; uint8_t rp[16],u[16]; unrank(orbrep[o],rp); int ok=1;
      for(int j=0;j<nc && ok;j++){ compose(rp,C[j],u); if(orb[rank_of(u)]==o) ok=0; }
      if(ok){ idx[o]=na; ids[na++]=o; } }
    if(na==0){ free(ids); free(idx); continue; }
    // conflict graph
    int cap=1<<20; int *ea=malloc(sizeof(int)*cap), *eb=malloc(sizeof(int)*cap); int ne=0;
    for(int a=0;a<na;a++){ int o=ids[a]; uint8_t rp[16],u[16]; unrank(orbrep[o],rp);
      for(int j=0;j<nc;j++){ compose(rp,C[j],u); int o2=orb[rank_of(u)]; int b=idx[o2]; if(b>a){ if(ne>=cap){cap*=2; ea=realloc(ea,sizeof(int)*cap); eb=realloc(eb,sizeof(int)*cap);} ea[ne]=a; eb[ne]=b; ne++; } } }
    // adjacency (with duplicates ok)
    adjstart=calloc(na+1,sizeof(int)); for(int e=0;e<ne;e++){adjstart[ea[e]+1]++;adjstart[eb[e]+1]++;}
    for(int a=0;a<na;a++) adjstart[a+1]+=adjstart[a];
    adj=malloc(sizeof(int)*(2*ne+1)); int *fill=calloc(na,sizeof(int));
    for(int e=0;e<ne;e++){ adj[adjstart[ea[e]]+fill[ea[e]]++]=eb[e]; adj[adjstart[eb[e]]+fill[eb[e]]++]=ea[e]; }
    wt=malloc(sizeof(int)*na); for(int a=0;a<na;a++) wt[a]=orbsz[ids[a]];
    // MWIS by randomized greedy + ILS (weighted: insert vertex, evict neighbours if gain)
    char *in=calloc(na,1); int *conf=calloc(na,sizeof(int)); int64_t W=0;
    int *ord=malloc(sizeof(int)*na); for(int a=0;a<na;a++) ord[a]=a;
    int64_t bW=0; char *bin=calloc(na,1);
    double tt=now(); int64_t iters = 200LL*na + 20000;
    if(na<=64*BW){
      for(int a=0;a<na;a++){ memset(&nonadj[a],0,sizeof(bs_t)); for(int b=0;b<na;b++) if(b!=a) nonadj[a].w[b/64]|=1ULL<<(b%64); }
      for(int a=0;a<na;a++) for(int k=adjstart[a];k<adjstart[a+1];k++){ int b=adj[k]; nonadj[a].w[b/64]&=~(1ULL<<(b%64)); }
      bs_t P; memset(&P,0,sizeof P); for(int a=0;a<na;a++) P.w[a/64]|=1ULL<<(a%64);
      bs_t S0; memset(&S0,0,sizeof S0); ewt=wt; ena=na; ebest=0; enodes=0; memset(&ebestset,0,sizeof ebestset);
      bb(P,0,S0);
      bW=ebest; for(int a=0;a<na;a++) bin[a]=(ebestset.w[a/64]>>(a%64))&1;
      iters = (enodes>20000000)? iters : 0;
    }
    for(int64_t it=0; it<iters; it++){
      int v = rnd()%na; if(in[v]) continue;
      // gain = wt[v] - sum wt of in-neighbours
      int64_t loss=0; for(int k=adjstart[v];k<adjstart[v+1];k++){ int u=adj[k]; if(in[u]) loss+=wt[u]; }
      // dedupe issue: duplicates in adj could double count; tolerate (conservative)
      if((int64_t)wt[v] - loss >= 0 || rnd()%(64)==0){
        for(int k=adjstart[v];k<adjstart[v+1];k++){ int u=adj[k]; if(in[u]){ in[u]=0; W-=wt[u]; } }
        in[v]=1; W+=wt[v];
      }
      if(W>bW){ bW=W; memcpy(bin,in,na); }
    }
    (void)tt; (void)ord; (void)conf;
    if(bW>best){ best=bW;
      // write code
      FILE*f=fopen(argv[5],"w"); int64_t cnt=0;
      for(int64_t s=0;s<NF;s++){ int o=orb[s]; int a=idx[o]; if(a>=0 && bin[a]){ uint8_t q[16]; unrank(s,q); for(int j=0;j<n;j++) fprintf(f,"%d%c",q[j],j==n-1?'\n':' '); cnt++; } }
      fclose(f); bestcnt=cnt;
      fprintf(stderr,"trial %d |orbits|=%d admissible=%d edges=%d best=%lld (written %lld) t=%.0f\n",trial,norb,na,ne,(long long)best,(long long)cnt,now()-t0);
    }
    free(ids);free(idx);free(ea);free(eb);free(adjstart);free(adj);free(fill);free(wt);free(in);free(conf);free(ord);free(bin);
  }
  (void)bestcode;
  printf("n=%d d=%d best=%lld trials=%d\n",n,d,(long long)bestcnt,trial);
  return 0;
}
