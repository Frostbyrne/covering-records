// perm.c — ARW-style iterated local search for permutation codes:
// maximum independent set in the Cayley graph of S_n whose edges join permutations at
// Hamming distance < d. The graph is implicit: neighbours of s are s∘p for p in the
// connection set P = { p : 1 <= d(p,id) < d }.
// usage: perm n d seed seconds outfile [target]
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <sys/time.h>
static double now(void){struct timeval tv;gettimeofday(&tv,0);return tv.tv_sec+tv.tv_usec*1e-6;}
static uint64_t rs; static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static int n,d; static int64_t NF; static int64_t fact[16];
static uint8_t (*P)[16]; static int np;
static inline int64_t rank_of(const uint8_t*p){ // Lehmer code
  int64_t r=0; uint16_t used=0;
  for(int i=0;i<n;i++){ int c=__builtin_popcount(used & ((1u<<p[i])-1)); r += (int64_t)(p[i]-c)*fact[n-1-i]; used|=1u<<p[i]; }
  return r;
}
static inline void unrank(int64_t r, uint8_t*p){
  uint16_t used=0;
  for(int i=0;i<n;i++){ int64_t f=fact[n-1-i]; int k=r/f; r%=f;
    for(int v=0;v<n;v++) if(!(used>>v&1)){ if(k==0){p[i]=v;used|=1u<<v;break;} k--; } }
}
static int ham(const uint8_t*a,const uint8_t*b){int c=0;for(int i=0;i<n;i++)c+=a[i]!=b[i];return c;}
static uint8_t *insol; static int32_t *tight; static int64_t *sol; static int64_t *solpos; static int64_t ns=0;
static int64_t nbr[200000]; static int deg;
static int neighbors(int64_t v, int64_t*out){ uint8_t s[16],u[16]; unrank(v,s);
  for(int j=0;j<np;j++){ for(int i=0;i<n;i++) u[i]=s[P[j][i]]; out[j]=rank_of(u);} return np; }
static void ins(int64_t v){ insol[v]=1; solpos[v]=ns; sol[ns++]=v; int k=neighbors(v,nbr); for(int j=0;j<k;j++) tight[nbr[j]]++; }
static void del(int64_t v){ insol[v]=0; int64_t p=solpos[v]; int64_t last=sol[--ns]; sol[p]=last; solpos[last]=p; int k=neighbors(v,nbr); for(int j=0;j<k;j++) tight[nbr[j]]--; }
static int adjacent(int64_t a,int64_t b){ uint8_t x[16],y[16]; unrank(a,x); unrank(b,y); int h=ham(x,y); return h>0 && h<d; }
// try (1,2)-swap around solution vertex x; returns 1 if improved
static int64_t L[200000];
static int try_swap(int64_t x){
  int64_t *nb=malloc(sizeof(int64_t)*np); int k=neighbors(x,nb); int nl=0;
  for(int j=0;j<k;j++){ int64_t u=nb[j]; if(!insol[u] && tight[u]==1) L[nl++]=u; }
  free(nb);
  if(nl<2) return 0;
  // random order search for non-adjacent pair
  for(int a=0;a<nl;a++){ int r=a+rnd()%(nl-a); int64_t t=L[a];L[a]=L[r];L[r]=t; }
  for(int a=0;a<nl;a++) for(int b=a+1;b<nl;b++) if(!adjacent(L[a],L[b])){
    del(x); ins(L[a]); ins(L[b]);
    // greedily add any further free vertices among L
    for(int c=0;c<nl;c++) if(!insol[L[c]] && tight[L[c]]==0) ins(L[c]);
    return 1; }
  return 0;
}
static void local_search(void){
  int improved=1;
  while(improved){ improved=0;
    for(int64_t i=0;i<ns;i++){ if(try_swap(sol[i])){ improved=1; } }
  }
}
int main(int argc,char**argv){
  if(argc<6){fprintf(stderr,"usage: perm n d seed seconds outfile [target]\n");return 1;}
  n=atoi(argv[1]); d=atoi(argv[2]); rs=strtoull(argv[3],0,10)*0x9E3779B97F4A7C15ULL+7; double tl=atof(argv[4]);
  int64_t target = argc>6? atoll(argv[6]) : 1LL<<60;
  fact[0]=1; for(int i=1;i<=n;i++) fact[i]=fact[i-1]*i; NF=fact[n];
  // connection set
  P=malloc(sizeof(*P)*200000); np=0; uint8_t p[16], id[16]; for(int i=0;i<n;i++) id[i]=i;
  for(int64_t r=1;r<NF;r++){ unrank(r,p); int h=ham(p,id); if(h<d){ if(np>=200000){fprintf(stderr,"conn too big\n");return 1;} memcpy(P[np++],p,16);} }
  fprintf(stderr,"n=%d d=%d |S_n|=%lld degree=%d\n",n,d,(long long)NF,np);
  insol=calloc(NF,1); tight=calloc(NF,4); sol=malloc(NF*8); solpos=malloc(NF*8);
  // random greedy init
  int64_t *perm_order=malloc(NF*8); for(int64_t i=0;i<NF;i++) perm_order[i]=i;
  for(int64_t i=NF-1;i>0;i--){ int64_t j=rnd()%(i+1); int64_t t=perm_order[i]; perm_order[i]=perm_order[j]; perm_order[j]=t; }
  if(argc>7){ FILE*fi=fopen(argv[7],"r"); int a[16]; while(1){ int ok=1; for(int j=0;j<n;j++) if(fscanf(fi,"%d",&a[j])!=1){ok=0;break;} if(!ok)break; uint8_t q[16]; for(int j=0;j<n;j++)q[j]=a[j]; int64_t v=rank_of(q); if(!insol[v]&&tight[v]==0) ins(v); } fclose(fi); fprintf(stderr,"loaded %lld\n",(long long)ns); }
  for(int64_t i=0;i<NF;i++){ int64_t v=perm_order[i]; if(!insol[v] && tight[v]==0) ins(v); }
  local_search();
  int64_t best=ns; int64_t *bestsol=malloc(NF*8); memcpy(bestsol,sol,ns*8);
  fprintf(stderr,"init %lld\n",(long long)ns);
  double t0=now(); int64_t it=0;
  while(now()-t0<tl && best<target){
    it++;
    // perturbation: insert 1 (sometimes 2) random non-solution vertices, evicting their solution neighbours
    int kk = (rnd()%8==0)?2:1;
    for(int z=0;z<kk;z++){
      int64_t v;
      if(rnd()%2){ v=rnd()%NF; } else { // near a random solution vertex (2-hop locality)
        int64_t x=sol[rnd()%ns]; int k=neighbors(x,nbr); v=nbr[rnd()%k]; }
      if(insol[v]) continue;
      int k=neighbors(v,nbr); int64_t tmp[4096]; int nt=0;
      for(int j=0;j<k;j++) if(insol[nbr[j]] && nt<4096) tmp[nt++]=nbr[j];
      for(int j=0;j<nt;j++) del(tmp[j]);
      ins(v);
      for(int j=0;j<nt;j++){ int64_t nb2[1]; (void)nb2; int64_t *bb=malloc(sizeof(int64_t)*np); int k2=neighbors(tmp[j],bb);
        for(int q=0;q<k2;q++) if(!insol[bb[q]] && tight[bb[q]]==0) ins(bb[q]); free(bb); }
    }
    // fill free vertices near changes: global scan is too slow; do local search
    local_search();
    if(ns>best){ best=ns; memcpy(bestsol,sol,ns*8); fprintf(stderr,"it %lld best %lld t=%.0f\n",(long long)it,(long long)best,now()-t0); }
    else if(ns < best - 1 - (int64_t)(rnd()%3)){ // restore best occasionally
      if(rnd()%4==0){ while(ns) del(sol[ns-1]); for(int64_t i=0;i<best;i++) ins(bestsol[i]); }
    }
  }
  FILE*f=fopen(argv[5],"w"); uint8_t q[16];
  for(int64_t i=0;i<best;i++){ unrank(bestsol[i],q); for(int j=0;j<n;j++) fprintf(f,"%d%c",q[j],j==n-1?'\n':' '); } fclose(f);
  printf("n=%d d=%d best=%lld iters=%lld t=%.0f\n",n,d,(long long)best,(long long)it,now()-t0);
  return 0;
}
