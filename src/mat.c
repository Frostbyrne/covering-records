// mat.c — matrix-method search for binary covering codes.
// A code C = { x in F2^n : Hx in S } with H an m x n binary matrix (columns h_1..h_n in F2^m)
// and S a subset of F2^m has |C| = |S| * 2^(n-rank H) and covering radius <= R iff
// S + D = F2^m, where D = { sums of at most R columns of H }  (requires rank H = m).
// We search jointly over H (column replacement moves) and S (weighted local search).
// usage: mat n R m s seed seconds outfile [K]
// output: first line "H", then m lines... actually: line "n m R s", then n lines (columns as ints), then s lines (syndromes).
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <sys/time.h>
static double now(void){struct timeval tv;gettimeofday(&tv,0);return tv.tv_sec+tv.tv_usec*1e-6;}
static uint64_t rs;
static inline uint64_t rnd(void){ rs ^= rs<<13; rs ^= rs>>7; rs ^= rs<<17; return rs; }

static int n,R,m,S; static uint32_t N;
static uint32_t col[64]; static int Q=2; static int ncol; // ncol = n (q=2) or 2n (q=4)
static uint32_t *D; static int nd; static uint8_t *inD;
static uint16_t *cnt; static int32_t *sumslot; static uint32_t *w; static int32_t *slotof;
static uint32_t *code; static int64_t *loss; static int64_t *addtime; static uint32_t *remtime;
static uint32_t *unc,*uncpos; static int64_t nunc;

static uint32_t val(int i,int c){ // c-th nonzero value of coordinate i
  if(Q==2) return col[i];
  return c==0?col[2*i]:(c==1?col[2*i+1]:(col[2*i]^col[2*i+1])); }
static int nv(void){ return Q==2?1:3; }
static void rec(int start,int left,uint32_t acc){
  if(!inD[acc]){inD[acc]=1; D[nd++]=acc;}
  if(!left) return;
  for(int i=start;i<n;i++) for(int c=0;c<nv();c++) rec(i+1,left-1,acc^val(i,c));
}
static void buildD(void){ memset(inD,0,N); nd=0; rec(0,R,0); }
static inline void unc_add(uint32_t y){ uncpos[y]=nunc; unc[nunc++]=y; }
static inline void unc_del(uint32_t y){ uint32_t p=uncpos[y]; uint32_t last=unc[--nunc]; unc[p]=last; uncpos[last]=p; }
static void add_cw(int s, uint32_t v){
  code[s]=v; slotof[v]=s; loss[s]=0;
  for(int p=0;p<nd;p++){ uint32_t y=v^D[p]; cnt[y]++; sumslot[y]+=s;
    if(cnt[y]==1){ unc_del(y); loss[s]+=w[y]; } else if(cnt[y]==2){ loss[sumslot[y]-s]-=w[y]; } }
}
static void rem_cw(int s){
  uint32_t v=code[s]; slotof[v]=-1;
  for(int p=0;p<nd;p++){ uint32_t y=v^D[p]; cnt[y]--; sumslot[y]-=s;
    if(cnt[y]==0) unc_add(y); else if(cnt[y]==1) loss[sumslot[y]]+=w[y]; }
}
static void relabel(int from,int to){ uint32_t v=code[from]; for(int p=0;p<nd;p++) sumslot[v^D[p]]-= (from-to);
  code[to]=v; slotof[v]=to; loss[to]=loss[from]; addtime[to]=addtime[from]; }
static int64_t gain_of(uint32_t v){ int64_t g=0; for(int p=0;p<nd;p++){ uint32_t y=v^D[p]; if(!cnt[y]) g+=w[y]; } return g; }

static void reset_state(void){
  memset(cnt,0,N*2); memset(sumslot,0,N*4); nunc=0;
  for(uint32_t i=0;i<N;i++){ slotof[i]=-1; unc_add(i); }
}
// recompute coverage from scratch for current code[] and D (weights kept)
static void rebuild(void){
  uint32_t tmp[1<<16]; int s0=S; for(int i=0;i<s0;i++) tmp[i]=code[i];
  reset_state(); for(int i=0;i<s0;i++) add_cw(i,tmp[i]);
}
static int K=32; static int64_t step=0;
// run weighted LS for 'steps' iterations; returns 1 if covered
static int ls(int64_t steps){
  int tabu_add=2+S/50, tabu_rem=2+S/100;
  for(int64_t it=0; it<steps && nunc>0; it++){
    step++;
    uint32_t x=unc[rnd()%nunc];
    int64_t bg=-1; uint32_t bv=0; int ok=0;
    int tries = K<nd?K:nd;
    for(int t=0;t<tries;t++){ uint32_t v = x ^ D[(tries==nd)?t:rnd()%nd];
      if(slotof[v]>=0) continue; if(remtime[v] && step-remtime[v]<tabu_rem) continue;
      int64_t g=gain_of(v); if(g>bg||(g==bg&&(rnd()&1))){bg=g;bv=v;ok=1;} }
    if(!ok) continue;
    add_cw(S,bv);
    int bs=-1; int64_t bl=INT64_MAX;
    for(int s=0;s<S;s++){ if(step-addtime[s]<tabu_add) continue; if(loss[s]<bl||(loss[s]==bl&&(rnd()&1))){bl=loss[s];bs=s;} }
    if(bs<0) bs=rnd()%S;
    remtime[code[bs]]=(uint32_t)step; rem_cw(bs); relabel(S,bs); addtime[bs]=step;
    for(int64_t i=0;i<nunc;i++) w[unc[i]]++;
  }
  return nunc==0;
}
static int rank_of(void){ uint32_t b[32]={0}; int r=0; for(int i=0;i<ncol;i++){ uint32_t v=col[i]; for(int j=m-1;j>=0;j--) if(v>>j&1){ if(!b[j]){b[j]=v;r++;break;} v^=b[j]; } } return r; }

int main(int argc,char**argv){
  if(argc<8){fprintf(stderr,"usage: mat n R m s seed seconds outfile [K]\n");return 1;}
  n=atoi(argv[1]);R=atoi(argv[2]); if(getenv("Q")) Q=atoi(getenv("Q")); ncol = Q==2? n : 2*n;m=atoi(argv[3]);S=atoi(argv[4]); rs=strtoull(argv[5],0,10)*0x9E3779B97F4A7C15ULL+1; double tl=atof(argv[6]);
  if(argc>8)K=atoi(argv[8]);
  N=1u<<m;
  D=malloc(N*4); inD=malloc(N); cnt=malloc(N*2); sumslot=malloc(N*4); w=malloc(N*4); slotof=malloc(N*4);
  unc=malloc(N*4); uncpos=malloc(N*4); remtime=calloc(N,4);
  code=malloc((S+1)*4); loss=calloc(S+1,8); addtime=calloc(S+1,8);
  for(uint32_t i=0;i<N;i++) w[i]=1;
  // random H with full rank
  if(getenv("HFILE")){ FILE*hf=fopen(getenv("HFILE"),"r"); for(int i=0;i<ncol;i++) if(fscanf(hf,"%u",&col[i])!=1) return 3; fclose(hf); }
  else do { for(int i=0;i<ncol;i++){ do col[i]=rnd()%N; while(!col[i]); } } while(rank_of()<m);
  int fixH = getenv("FIXH")!=NULL;
  buildD(); reset_state();
  for(int s=0;s<S;s++){ uint32_t v; do v=rnd()%N; while(slotof[v]>=0); add_cw(s,v); }
  double t0=now(); int64_t inner = 2000 + 20LL*S;
  int64_t cur = 1LL<<62; int64_t outer=0;
  int64_t Sls = getenv("SLS")? atoll(getenv("SLS")) : 300;
  int ncm = getenv("NCM")? atoi(getenv("NCM")) : 20;
  while(now()-t0<tl){
    if(ls(Sls)) break;
    if(fixH) continue;
    for(int k=0;k<ncm;k++){
      int i=rnd()%ncol; uint32_t old=col[i];
      uint32_t nv2 = (rnd()%4==0)? (uint32_t)(rnd()%N) : (old ^ (1u<<(rnd()%m)));
      if(!nv2) continue;
      int64_t before=nunc;
      col[i]=nv2;
      if(rank_of()<m){ col[i]=old; continue; }
      buildD(); rebuild();
      if((int64_t)nunc > before + ((rnd()%16==0)?1:0)){ col[i]=old; buildD(); rebuild(); }
      if(nunc==0) break;
    }
    if(nunc==0) break;
    outer++;
    if((outer&1023)==0) fprintf(stderr,"outer %lld unc %lld |D|=%d t=%.0f\n",(long long)outer,(long long)nunc,nd,now()-t0);
  }
  if(nunc==0){
    FILE*f=fopen(argv[7],"w"); fprintf(f,"%d %d %d %d %d\n",n,m,R,S,Q);
    for(int i=0;i<ncol;i++) fprintf(f,"%u\n",col[i]); for(int s=0;s<S;s++) fprintf(f,"%u\n",code[s]); fclose(f);
    printf("FOUND q=%d n=%d R=%d m=%d s=%d size=%lld t=%.1f\n",Q,n,R,m,S,(long long)S<<(ncol-m),now()-t0); return 0;
  }
  printf("FAIL n=%d R=%d m=%d s=%d unc=%lld t=%.1f\n",n,R,m,S,(long long)nunc,now()-t0); return 2;
}
