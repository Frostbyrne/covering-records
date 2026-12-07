// wht.c — matrix-method covering codes by weighted tabu search over (H, S), where every
// replacement of one column of H, or of one element of S, is scored exactly for all 2^m
// candidate values at once with Walsh–Hadamard transforms.
//   C = { x in F2^n : Hx in S },  |C| = |S| 2^(n-m),  covering radius <= R  iff  S + D = F2^m,
//   D = { sums of at most R columns of H }   (H of full rank m).
// usage: wht n R m s seed seconds outfile [initcert]
// Output certificate format (same as mat.c): "n m R s 2", n columns, s syndromes.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <sys/time.h>
static double now(void){struct timeval tv;gettimeofday(&tv,0);return tv.tv_sec+tv.tv_usec*1e-6;}
static uint64_t rs; static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static int n,R,m,S; static uint32_t N; static int Q=2, ncol;
static uint32_t col[64], syn[4096];
static int64_t *w;            // weights
static uint8_t *mk, *mk2;     // marks
static int64_t *fa,*fb;       // WHT buffers
static uint32_t *Dl; static int nD;

static void wht(int64_t*a){ for(uint32_t h=1;h<N;h<<=1) for(uint32_t i=0;i<N;i+=h<<1) for(uint32_t j=i;j<i+h;j++){ int64_t x=a[j],y=a[j+h]; a[j]=x+y; a[j+h]=x-y; } }
// enumerate sums of at most r columns among columns except 'skip' into Dl (distinct)
static uint8_t *inD;
static inline int nvals(void){ return Q==2?1:3; }
static inline uint32_t valof(int i,int c){ if(Q==2) return col[i]; return c==0?col[2*i]:(c==1?col[2*i+1]:(col[2*i]^col[2*i+1])); }
static void rec(int start,int left,uint32_t acc,int skip){ if(!inD[acc]){inD[acc]=1; Dl[nD++]=acc;} if(!left) return; for(int i=start;i<n;i++) if(i!=skip) for(int c=0;c<nvals();c++) rec(i+1,left-1,acc^valof(i,c),skip); }
static void buildD(int r,int skip){ for(int k=0;k<nD;k++) inD[Dl[k]]=0; nD=0; rec(0,r,0,skip); }
static int rank_of(void){ uint32_t b[32]={0}; int r=0; for(int i=0;i<ncol;i++){ uint32_t v=col[i]; for(int j=m-1;j>=0;j--) if(v>>j&1){ if(!b[j]){b[j]=v;r++;break;} v^=b[j]; } } return r; }
static int64_t uncovered(void){ // true count with current H,S
  buildD(R,-1); memset(mk,0,N);
  for(int s=0;s<S;s++) for(int k=0;k<nD;k++) mk[syn[s]^Dl[k]]=1;
  int64_t u=0; for(uint32_t y=0;y<N;y++) if(!mk[y]) u++; return u;
}
static uint32_t *Dsave; static int nDsave;
int main(int argc,char**argv){
  if(argc<8){fprintf(stderr,"usage: wht n R m s seed seconds outfile [initcert]\n");return 1;}
  n=atoi(argv[1]);R=atoi(argv[2]);m=atoi(argv[3]);S=atoi(argv[4]); rs=strtoull(argv[5],0,10)*0x9E3779B97F4A7C15ULL+11; double tl=atof(argv[6]);
  N=1u<<m; if(getenv("Q")) Q=atoi(getenv("Q")); ncol = Q==2? n : 2*n;
  w=malloc(N*8); mk=malloc(N); mk2=malloc(N); fa=malloc(N*8); fb=malloc(N*8); Dl=malloc(N*4); inD=calloc(N,1); Dsave=malloc(N*4);
  for(uint32_t y=0;y<N;y++) w[y]=1;
  if(argc>8){ FILE*f=fopen(argv[8],"r"); int a,b,c,d,e; if(fscanf(f,"%d %d %d %d %d",&a,&b,&c,&d,&e)!=5) return 3;
    for(int i=0;i<ncol;i++) if(fscanf(f,"%u",&col[i])!=1) return 3; int s0=0; uint32_t v; while(s0<S && fscanf(f,"%u",&v)==1) syn[s0++]=v; fclose(f);
    while(s0<S){ syn[s0++]=rnd()%N; } }
  else { do { for(int i=0;i<ncol;i++){ do col[i]=rnd()%N; while(!col[i]); } } while(rank_of()<m);
    for(int s=0;s<S;s++) syn[s]=rnd()%N; }
  int64_t *tabuC=calloc(ncol,8), *tabuS=calloc(S,8);
  int64_t best=uncovered(); double t0=now(); int64_t it=0;
  int tc = 2 + ncol/4, ts = 2 + S/4;
  while(best>0 && now()-t0<tl){
    it++;
    int64_t bestval=INT64_MAX; int btype=-1, bidx=-1; uint32_t bval=0;
    // ---- column moves ----
    for(int i=0;i<ncol;i++){
      if(it-tabuC[i] < tc) continue;
      int crd = Q==2? i : i/2; uint32_t partner = Q==2? 0 : col[i^1];
      // fixed part A = S + (D^R_{-crd} U (partner + D^{R-1}_{-crd}));  moving part B = S + (D^{R-1} U partner + D^{R-1})
      buildD(R,crd); memset(mk,0,N); for(int s=0;s<S;s++) for(int k=0;k<nD;k++) mk[syn[s]^Dl[k]]=1;
      buildD(R-1,crd); memset(mk2,0,N); for(int s=0;s<S;s++) for(int k=0;k<nD;k++) mk2[syn[s]^Dl[k]]=1;
      if(Q==4){ for(int s=0;s<S;s++) for(int k=0;k<nD;k++){ mk[syn[s]^Dl[k]^partner]=1; mk2[syn[s]^Dl[k]^partner]=1; } }
      for(uint32_t y=0;y<N;y++){ fa[y]= mk[y]?0:w[y]; fb[y]= mk2[y]?0:1; }
      wht(fa); wht(fb); for(uint32_t y=0;y<N;y++) fa[y]*=fb[y]; wht(fa);
      // fa[c]/N = weighted uncovered if column i := c
      for(int tries=0;tries<4;tries++){
        int64_t bv=INT64_MAX; uint32_t bc=0;
        for(uint32_t c=1;c<N;c++){ if(c==col[i]) continue; int64_t v=fa[c]; if(v<bv || (v==bv && (rnd()&1))){bv=v;bc=c;} }
        uint32_t old=col[i]; col[i]=bc; int ok = rank_of()==m && (Q==2 || (bc!=partner)); col[i]=old;
        if(ok){ if(bv/(int64_t)N < bestval){ bestval=bv/(int64_t)N; btype=0; bidx=i; bval=bc; } break; }
        fa[bc]=INT64_MAX;
      }
    }
    // ---- syndrome moves ----
    buildD(R,-1); memcpy(Dsave,Dl,nD*4); nDsave=nD;
    // per-word cover count by (S + D)
    static uint16_t *cc=NULL; if(!cc) cc=malloc(N*2);
    memset(cc,0,N*2); for(int s=0;s<S;s++) for(int k=0;k<nDsave;k++) cc[syn[s]^Dsave[k]]++;
    for(uint32_t y=0;y<N;y++) fb[y]=0; for(int k=0;k<nDsave;k++) fb[Dsave[k]]=1; wht(fb);
    for(int j=0;j<S;j++){
      if(it-tabuS[j] < ts) continue;
      for(int k=0;k<nDsave;k++) cc[syn[j]^Dsave[k]]--;
      int64_t W0=0; for(uint32_t y=0;y<N;y++){ fa[y]= cc[y]?0:w[y]; W0+=fa[y]; }
      for(int k=0;k<nDsave;k++) cc[syn[j]^Dsave[k]]++;
      wht(fa); for(uint32_t y=0;y<N;y++) fa[y]*=fb[y]; wht(fa);
      // uncovered after s' = W0 - corr(s')  ; corr(s') = fa[s']/N
      for(uint32_t c=0;c<N;c++){ int64_t v = W0 - fa[c]/(int64_t)N; if(v<bestval || (v==bestval && (rnd()&3)==0)){
          int dup=0; for(int t=0;t<S;t++) if(syn[t]==c){dup=1;break;} if(dup) continue; bestval=v; btype=1; bidx=j; bval=c; } }
    }
    if(btype<0){ for(int i=0;i<n;i++) tabuC[i]=0; for(int j=0;j<S;j++) tabuS[j]=0; continue; }
    if(btype==0){ col[bidx]=bval; tabuC[bidx]=it; } else { syn[bidx]=bval; tabuS[bidx]=it; }
    // weights and true uncovered
    int64_t u=uncovered();
    for(uint32_t y=0;y<N;y++) if(!mk[y]) w[y]++;
    if(u<best){ best=u; fprintf(stderr,"it %lld unc %lld t=%.1f\n",(long long)it,(long long)u,now()-t0); }
  }
  if(best==0){
    FILE*f=fopen(argv[7],"w"); fprintf(f,"%d %d %d %d %d\n",n,m,R,S,Q);
    for(int i=0;i<ncol;i++) fprintf(f,"%u\n",col[i]); for(int s=0;s<S;s++) fprintf(f,"%u\n",syn[s]); fclose(f);
    printf("FOUND q=%d n=%d R=%d m=%d s=%d size=%lld it=%lld t=%.1f\n",Q,n,R,m,S,(long long)S<<(ncol-m),(long long)it,now()-t0); return 0; }
  printf("FAIL n=%d R=%d m=%d s=%d best_unc=%lld it=%lld t=%.1f\n",n,R,m,S,(long long)best,(long long)it,now()-t0); return 2;
}
