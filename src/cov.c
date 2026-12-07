// cov.c — weighted local search for covering codes in mixed-radix Hamming spaces.
// Usage: cov "r1,r2,...,rn" R M seed seconds outfile
//   radices list (e.g. 3,3,3,3,2,2) ; finds code of size M with covering radius R.
// Output: one codeword per line as digit string (coordinate 0 first).
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#include <sys/time.h>
static double now(void){struct timeval tv;gettimeofday(&tv,0);return tv.tv_sec+tv.tv_usec*1e-6;}

static int n, R, M;
static int rad[64];
static int64_t wt[64];
static int64_t N;
static int bsz;           // ball size
static int *pat_cnt;      // per pattern: number of changed coordinates
static int *pat_pos;      // bsz*R
static int *pat_inc;      // bsz*R

static uint16_t *cnt;
static int32_t *sumslot;
static uint32_t *w;
static int32_t *slotof;   // point -> slot or -1
static int64_t *code;     // slot -> point
static int64_t *loss;
static int32_t *unc; static int32_t *uncpos; static int64_t nunc;
static int64_t *addtime; // slot -> step added
static uint32_t *remtime;

static uint64_t rs;
static int EX=0; static int64_t *gainarr; static int64_t *ballb3;
static inline uint64_t rnd(void){ rs ^= rs<<13; rs ^= rs>>7; rs ^= rs<<17; return rs; }

static void gen_patterns(void){
  // enumerate all nonzero error patterns of weight <= R
  int cap = 1<<20; int k=0;
  pat_cnt = malloc(sizeof(int)*cap); pat_pos = malloc(sizeof(int)*cap*R); pat_inc = malloc(sizeof(int)*cap*R);
  pat_cnt[k++] = 0; // zero pattern
  int pos[16], inc[16];
  // recursive via stack
  for (int wgt=1; wgt<=R; wgt++){
    // choose positions combination
    for (int i=0;i<wgt;i++) pos[i]=i;
    while (1){
      // iterate over increments
      for (int i=0;i<wgt;i++) inc[i]=1;
      while (1){
        if (k>=cap){ fprintf(stderr,"ball too big\n"); exit(1);}
        pat_cnt[k]=wgt; for(int i=0;i<wgt;i++){pat_pos[k*R+i]=pos[i]; pat_inc[k*R+i]=inc[i];}
        k++;
        int i=wgt-1; while(i>=0 && inc[i]==rad[pos[i]]-1){inc[i]=1;i--;}
        if(i<0)break; inc[i]++;
      }
      int i=wgt-1; while(i>=0 && pos[i]==n-wgt+i) i--;
      if(i<0)break; pos[i]++; for(int j=i+1;j<wgt;j++)pos[j]=pos[j-1]+1;
    }
  }
  bsz=k;
}

static int64_t *ballbuf;
static inline int ball(int64_t x, int64_t *out){
  int d[64]; int64_t t=x;
  for(int i=0;i<n;i++){ d[i]=t%rad[i]; t/=rad[i]; }
  for(int p=0;p<bsz;p++){
    int64_t y=x; int c=pat_cnt[p];
    for(int j=0;j<c;j++){ int i=pat_pos[p*R+j]; int nd=d[i]+pat_inc[p*R+j]; if(nd>=rad[i]) nd-=rad[i]; y += (int64_t)(nd-d[i])*wt[i]; }
    out[p]=y;
  }
  return bsz;
}

static inline void unc_add(int64_t y){ uncpos[y]=nunc; unc[nunc++]=y; }
static inline void unc_del(int64_t y){ int64_t p=uncpos[y]; int64_t last=unc[--nunc]; unc[p]=last; uncpos[last]=p; }

static void add_cw(int s, int64_t v, int64_t *buf){
  code[s]=v; slotof[v]=s; loss[s]=0;
  ball(v,buf);
  for(int p=0;p<bsz;p++){ int64_t y=buf[p];
    cnt[y]++; sumslot[y]+=s;
    if(cnt[y]==1){ unc_del(y); loss[s]+=w[y]; if(EX){ ball(y,ballb3); for(int q=0;q<bsz;q++) gainarr[ballb3[q]]-=w[y]; } }
    else if(cnt[y]==2){ int u=sumslot[y]-s; loss[u]-=w[y]; }
  }
}
static void rem_cw(int s, int64_t *buf){
  int64_t v=code[s]; slotof[v]=-1;
  ball(v,buf);
  for(int p=0;p<bsz;p++){ int64_t y=buf[p];
    cnt[y]--; sumslot[y]-=s;
    if(cnt[y]==0){ unc_add(y); if(EX){ ball(y,ballb3); for(int q=0;q<bsz;q++) gainarr[ballb3[q]]+=w[y]; } }
    else if(cnt[y]==1){ int u=sumslot[y]; loss[u]+=w[y]; }
  }
  code[s]=-1;
}

static int64_t gain_of(int64_t v, int64_t *buf){
  ball(v,buf); int64_t g=0;
  for(int p=0;p<bsz;p++){ int64_t y=buf[p]; if(cnt[y]==0) g+=w[y]; }
  return g;
}

int main(int argc, char**argv){
  if(argc<7){fprintf(stderr,"usage\n");return 1;}
  char *s=argv[1]; n=0; while(*s){ rad[n++]=strtol(s,&s,10); if(*s==',')s++; }
  R=atoi(argv[2]); M=atoi(argv[3]); rs=strtoull(argv[4],0,10)*2654435761ULL+12345; if(!rs)rs=1;
  double tlim=atof(argv[5]); const char*outf=argv[6];
  int K = argc>7? atoi(argv[7]) : 48;   // candidate sample size
  N=1; for(int i=0;i<n;i++){ wt[i]=N; N*=rad[i]; }
  gen_patterns();
  fprintf(stderr,"n=%d N=%lld ball=%d R=%d M=%d\n",n,(long long)N,bsz,R,M);
  cnt=calloc(N,2); sumslot=calloc(N,4); w=malloc(N*4); slotof=malloc(N*4);
  unc=malloc(N*4); uncpos=malloc(N*4); remtime=calloc(N,4);
  code=malloc((M+1)*8); loss=calloc(M+1,8); addtime=calloc(M+1,8);
  for(int64_t i=0;i<N;i++){ w[i]=1; slotof[i]=-1; }
  nunc=0; for(int64_t i=0;i<N;i++) unc_add(i);
  int64_t *buf=malloc(sizeof(int64_t)*bsz), *buf2=malloc(sizeof(int64_t)*bsz);
  EX = argc>9 ? atoi(argv[9]) : 0; ballb3=malloc(sizeof(int64_t)*bsz);
  if(EX){ gainarr=malloc(N*8); for(int64_t i=0;i<N;i++) gainarr[i]=bsz; }
  // greedy-ish init: random uncovered point's ball, pick best of K
  int s2start=0;
  if(argc>10){ FILE*fi=fopen(argv[10],"r"); char line[256]; while(s2start<M && fgets(line,sizeof line,fi)){ if((int)strlen(line)<n) continue; int64_t v=0; for(int i=n-1;i>=0;i--) v=v*rad[i]+(line[i]-'0'); if(slotof[v]<0){ add_cw(s2start,v,buf); s2start++; } } fclose(fi); fprintf(stderr,"loaded %d words, unc=%lld\n",s2start,(long long)nunc); }
  for(int s2=s2start;s2<M;s2++){
    int64_t best=-1,bg=-1;
    if(nunc==0){ int64_t v; do v=rnd()%N; while(slotof[v]>=0); best=v; }
    else for(int t=0;t<K;t++){ int64_t x=unc[rnd()%nunc]; ball(x,buf2); int64_t v=buf2[rnd()%bsz]; if(slotof[v]>=0)continue; int64_t g=gain_of(v,buf); if(g>bg){bg=g;best=v;} }
    if(best<0){ do best=rnd()%N; while(slotof[best]>=0);}
    add_cw(s2,best,buf);
  }
  int64_t bestunc=nunc; double t0=now(); int64_t step=0;
  int tabu_add = 2 + M/50, tabu_rem = 2 + M/100;
  int minM = argc>8 ? atoi(argv[8]) : M;  // descend down to minM
  int found_any=0;
  for(;;){
    while(nunc>0){
      step++;
      if((step&1023)==0){ double el=now()-t0; if(el>tlim) break;
        if((step&((1<<20)-1))==0) fprintf(stderr,"M=%d step %lld unc %lld best %lld t=%.0f\n",M,(long long)step,(long long)nunc,(long long)bestunc,el);
      }
      int64_t x=unc[rnd()%nunc];
      ball(x,buf2);
      int64_t bv=-1, bg=-1;
      if(EX){
        for(int t=0;t<bsz;t++){ int64_t v=buf2[t]; if(slotof[v]>=0) continue;
          if(remtime[v] && step-remtime[v] < tabu_rem) continue;
          int64_t g=gainarr[v]; if(g>bg || (g==bg && (rnd()&1))){bg=g;bv=v;} }
      } else {
      int tries = K < bsz ? K : bsz;
      for(int t=0;t<tries;t++){
        int64_t v = (tries==bsz)? buf2[t] : buf2[rnd()%bsz];
        if(slotof[v]>=0) continue;
        if(remtime[v] && step-remtime[v] < tabu_rem) continue;
        int64_t g=gain_of(v,buf);
        if(g>bg || (g==bg && (rnd()&1))){bg=g;bv=v;}
      }
      }
      if(bv<0) continue;
      add_cw(M,bv,buf);           // temp slot M
      int bs=-1; int64_t bl=INT64_MAX;
      for(int s3=0;s3<M;s3++){ if(step-addtime[s3] < tabu_add) continue; int64_t l=loss[s3]; if(l<bl || (l==bl && (rnd()&1))){bl=l;bs=s3;} }
      if(bs<0) bs=rnd()%M;
      remtime[code[bs]]=(uint32_t)step;
      rem_cw(bs,buf);
      // relabel slot M -> bs
      { int64_t v=code[M]; ball(v,buf); for(int p=0;p<bsz;p++) sumslot[buf[p]] -= (M-bs);
        code[bs]=v; slotof[v]=bs; loss[bs]=loss[M]; code[M]=-1; addtime[bs]=step; }
      for(int64_t i=0;i<nunc;i++){ int64_t y=unc[i]; w[y]++; if(EX){ ball(y,ballb3); for(int q=0;q<bsz;q++) gainarr[ballb3[q]]++; } }
      if(nunc<bestunc){ bestunc=nunc; }
    }
    double el=now()-t0;
    if(nunc>0) break;
    found_any=1;
    char fn[512]; snprintf(fn,sizeof fn,"%s.M%d",outf,M);
    FILE*f=fopen(fn,"w");
    for(int s3=0;s3<M;s3++){ int64_t v=code[s3]; for(int i=0;i<n;i++){ fputc('0'+v%rad[i],f); v/=rad[i]; } fputc('\n',f);} fclose(f);
    printf("FOUND M=%d steps=%lld t=%.1f\n",M,(long long)step,el); fflush(stdout);
    if(M<=minM) return 0;
    // drop min-loss codeword, compact slots
    int bs=0; for(int s3=1;s3<M;s3++) if(loss[s3]<loss[bs]) bs=s3;
    rem_cw(bs,buf);
    if(bs!=M-1){ int64_t v=code[M-1]; ball(v,buf); for(int p=0;p<bsz;p++) sumslot[buf[p]] -= (M-1-bs);
      code[bs]=v; slotof[v]=bs; loss[bs]=loss[M-1]; addtime[bs]=addtime[M-1]; code[M-1]=-1; }
    M--; bestunc=nunc;
  }
  printf("FAIL M=%d best_unc=%lld steps=%lld t=%.1f\n",M,(long long)bestunc,(long long)step,now()-t0);
  return found_any?0:2;
}
