// wmix.c — mixed ternary/binary matrix-method covering codes, weighted tabu search over (H3,H2,S)
// scored by Fourier transforms on the syndrome group G = Z_3^a x Z_2^c.
//   word (x,y) in Z_3^t x Z_2^b,  syndrome (H3 x, H2 y) in G,  C = { (x,y) : syndrome in S }
//   |C| = |S| 3^(t-a) 2^(b-c),  covering radius <= R iff S + D = G, where
//   D = { (sum_{i in T3} e_i h_i , sum_{j in T2} g_j) : |T3|+|T2| <= R, e_i in {1,2} }.
// usage: wmix t b a c R s seed seconds outfile
// certificate: "t b a c R s" then t ternary columns (base-3 ints), b binary columns (ints), s syndromes
// (group element index u + 3^a * v).
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <sys/time.h>
static double now(void){struct timeval tv;gettimeofday(&tv,0);return tv.tv_sec+tv.tv_usec*1e-6;}
static uint64_t rs; static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static int t,b,a,c2,R,S; static uint32_t N3,N2,N; static uint32_t p3[24];
static uint32_t tc_[32], bc_[32], syn[16384];
static int64_t *w; static uint8_t *mk,*mk2; static uint32_t *Dl; static int nD; static uint8_t *inD;
static uint16_t *addLo; static uint32_t LOWN; static uint32_t *dbl3;
static inline uint32_t add3(uint32_t x,uint32_t y){ uint32_t xl=x%LOWN,xh=x/LOWN,yl=y%LOWN,yh=y/LOWN; return addLo[xl*LOWN+yl]+LOWN*addLo[xh*LOWN+yh]; }
static inline uint32_t gadd(uint32_t x,uint32_t y){ return add3(x%N3,y%N3) + N3*((x/N3)^(y/N3)); }
static inline uint32_t gneg(uint32_t x){ return dbl3[x%N3] + N3*(x/N3); }
static inline uint32_t tval(int i,int e){ return e==1? tc_[i] : dbl3[tc_[i]]; }
static inline uint32_t bval(int j){ return N3*bc_[j]; }
// D: sums over at most r coordinates (ternary 0..t-1, binary t..t+b-1), skipping coordinate 'skip'
static void rec(int start,int left,uint32_t acc,int skip){ if(!inD[acc]){inD[acc]=1; Dl[nD++]=acc;} if(!left) return;
  for(int i=start;i<t+b;i++){ if(i==skip) continue;
    if(i<t){ rec(i+1,left-1,gadd(acc,tval(i,1)),skip); rec(i+1,left-1,gadd(acc,tval(i,2)),skip); }
    else rec(i+1,left-1,gadd(acc,bval(i-t)),skip); } }
static void buildD(int r,int skip){ for(int k=0;k<nD;k++) inD[Dl[k]]=0; nD=0; if(r<0) return; rec(0,r,0,skip); }
static int rank3(void){ int M[32][24]; for(int i=0;i<t;i++){ uint32_t v=tc_[i]; for(int j=0;j<a;j++){M[i][j]=v%3; v/=3;} }
  int r=0; for(int j=0;j<a && r<t;j++){ int p=-1; for(int i=r;i<t;i++) if(M[i][j]){p=i;break;} if(p<0) continue;
    for(int k=0;k<a;k++){int x=M[r][k];M[r][k]=M[p][k];M[p][k]=x;} int inv=M[r][j]==1?1:2; for(int k=0;k<a;k++) M[r][k]=(M[r][k]*inv)%3;
    for(int i=0;i<t;i++) if(i!=r && M[i][j]){ int f=M[i][j]; for(int k=0;k<a;k++) M[i][k]=((M[i][k]-f*M[r][k])%3+3)%3; } r++; } return r; }
static int rank2(void){ uint32_t B[32]={0}; int r=0; for(int i=0;i<b;i++){ uint32_t v=bc_[i]; for(int j=c2-1;j>=0;j--) if(v>>j&1){ if(!B[j]){B[j]=v;r++;break;} v^=B[j]; } } return r; }
static int fullrank(void){ return (a==0||rank3()==a) && (c2==0||rank2()==c2); }
static double *Fa,*Fb,*Ga,*Gb; static int64_t *corr;
static void ft(double*A,double*B){
  for(uint32_t blk=0;blk<N2;blk++){ double*a0=A+blk*N3,*b0=B+blk*N3;
    for(uint32_t h=1;h<N3;h*=3) for(uint32_t i=0;i<N3;i+=3*h) for(uint32_t j=i;j<i+h;j++){
      double x0=a0[j],y0=b0[j],x1=a0[j+h],y1=b0[j+h],x2=a0[j+2*h],y2=b0[j+2*h];
      a0[j]=x0+x1+x2; b0[j]=y0+y1+y2;
      a0[j+h]=x0+(-y1)+(y2-x2); b0[j+h]=y0+(x1-y1)+(-x2);
      a0[j+2*h]=x0+(y1-x1)+(-y2); b0[j+2*h]=y0+(-x1)+(x2-y2); } }
  for(uint32_t h=1;h<N2;h<<=1) for(uint32_t i=0;i<N2;i+=h<<1) for(uint32_t j=i;j<i+h;j++) for(uint32_t u=0;u<N3;u++){
    uint32_t p=j*N3+u,q=(j+h)*N3+u; double x=A[p],y=A[q]; A[p]=x+y; A[q]=x-y; x=B[p]; y=B[q]; B[p]=x+y; B[q]=x-y; }
}
// corr[c] = sum_y f(y) g(y+c)
static void correlate(const int64_t*f,const int64_t*g){
  for(uint32_t y=0;y<N;y++){ Fa[y]=f[y]; Fb[y]=0; Ga[y]=g[y]; Gb[y]=0; }
  ft(Fa,Fb); ft(Ga,Gb);
  for(uint32_t x=0;x<N;x++){ uint32_t nx=gneg(x); if(nx<x) continue;
    double fa=Fa[nx],fb=Fb[nx],ga=Ga[x],gb=Gb[x]; double ha=fa*ga-fb*gb, hb=fa*gb+fb*ga-fb*gb;
    double fa2=Fa[x],fb2=Fb[x],ga2=Ga[nx],gb2=Gb[nx]; double ha2=fa2*ga2-fb2*gb2, hb2=fa2*gb2+fb2*ga2-fb2*gb2;
    Fa[x]=ha; Fb[x]=hb; if(nx!=x){ Fa[nx]=ha2; Fb[nx]=hb2; } }
  ft(Fa,Fb);
  for(uint32_t q=0;q<N;q++) corr[q]=(int64_t)llround(Fa[gneg(q)]/(double)N);
}
static int64_t uncov(void){ buildD(R,-1); memset(mk,0,N); for(int s=0;s<S;s++) for(int k=0;k<nD;k++) mk[gadd(syn[s],Dl[k])]=1;
  int64_t u=0; for(uint32_t y=0;y<N;y++) if(!mk[y]) u++; return u; }
static uint32_t *Ds,*Ds2; static int nDs,nDs2;
int main(int argc,char**argv){
  if(argc<10){fprintf(stderr,"usage: wmix t b a c R s seed seconds outfile\n");return 1;}
  t=atoi(argv[1]);b=atoi(argv[2]);a=atoi(argv[3]);c2=atoi(argv[4]);R=atoi(argv[5]);S=atoi(argv[6]);
  rs=strtoull(argv[7],0,10)*0x9E3779B97F4A7C15ULL+17; double tl=atof(argv[8]);
  p3[0]=1; for(int i=1;i<24;i++) p3[i]=p3[i-1]*3; N3=p3[a]; N2=1u<<c2; N=N3*N2;
  int LOW=(a+1)/2; LOWN=p3[LOW]; addLo=malloc(sizeof(uint16_t)*LOWN*LOWN);
  for(uint32_t x=0;x<LOWN;x++) for(uint32_t y=0;y<LOWN;y++){ uint32_t r=0,u=x,v=y; for(int i=0;i<LOW;i++){ r+=((u%3+v%3)%3)*p3[i]; u/=3; v/=3; } addLo[x*LOWN+y]=r; }
  dbl3=malloc(sizeof(uint32_t)*N3); for(uint32_t x=0;x<N3;x++){ uint32_t r=0,u=x; for(int i=0;i<a;i++){ r+=((2*(u%3))%3)*p3[i]; u/=3; } dbl3[x]=r; }
  w=malloc(N*8); mk=malloc(N); mk2=malloc(N); Dl=malloc(N*4); inD=calloc(N,1); Ds=malloc(N*4); Ds2=malloc(N*4);
  Fa=malloc(N*8); Fb=malloc(N*8); Ga=malloc(N*8); Gb=malloc(N*8); corr=malloc(N*8);
  int64_t *f=malloc(N*8), *g=malloc(N*8); uint16_t *cc=malloc(N*2);
  for(uint32_t y=0;y<N;y++) w[y]=1;
  do { for(int i=0;i<t;i++) tc_[i]= N3>1? (uint32_t)(rnd()%N3) : 0; for(int j=0;j<b;j++) bc_[j]= N2>1? (uint32_t)(rnd()%N2):0; } while(!fullrank());
  for(int s=0;s<S;s++){ uint32_t v; int dup; do{ v=rnd()%N; dup=0; for(int u=0;u<s;u++) if(syn[u]==v){dup=1;break;} }while(dup); syn[s]=v; }
  int nco=t+b; int64_t *tabC=calloc(nco,8), *tabS=calloc(S,8); int tcn=2+nco/4, tsn=2+S/4; int TOPK=6;
  int SAMP = getenv("SAMP")? atoi(getenv("SAMP")) : 12;
  int64_t best=uncov(); double t0=now(); int64_t it=0;
  static uint32_t btc[32],bbc[32],bsy[16384]; memcpy(btc,tc_,sizeof tc_); memcpy(bbc,bc_,sizeof bc_); memcpy(bsy,syn,4*S);
  fprintf(stderr,"t=%d b=%d a=%d c=%d R=%d S=%d N=%u start unc=%lld\n",t,b,a,c2,R,S,N,(long long)best);
  while(best>0 && now()-t0<tl){
    it++; int64_t bestval=INT64_MAX; int btype=-1,bidx=-1; uint32_t bv=0;
    for(int i=0;i<nco;i++){
      if(it-tabC[i]<tcn) continue;
      int tern = i<t; if(tern && N3<=1) continue; if(!tern && N2<=1) continue;
      buildD(R,i); memcpy(Ds,Dl,nD*4); nDs=nD; buildD(R-1,i); memcpy(Ds2,Dl,nD*4); nDs2=nD;
      memset(mk,0,N); for(int s=0;s<S;s++) for(int k=0;k<nDs;k++) mk[gadd(syn[s],Ds[k])]=1;
      memset(mk2,0,N); for(int s=0;s<S;s++) for(int k=0;k<nDs2;k++) mk2[gadd(syn[s],Ds2[k])]=1;
      int64_t W=0; for(uint32_t y=0;y<N;y++){ f[y]=mk[y]?0:w[y]; W+=f[y]; g[y]=mk2[y]; }
      correlate(f,g);
      if(!tern){ // binary column: candidates (0,cv); covered by cv+B: corr[gneg(N3*cv)] exact
        for(uint32_t cv=1;cv<N2;cv++){ if(cv==bc_[i-t]) continue; int64_t v=W-corr[gneg(N3*cv)];
          if(v<bestval){ uint32_t old=bc_[i-t]; bc_[i-t]=cv; int ok=fullrank(); bc_[i-t]=old; if(ok){bestval=v;btype=0;bidx=i;bv=cv;} } }
      } else {
        int64_t topv[8]; uint32_t topc[8]; int nt=0;
        for(uint32_t cu=1;cu<N3;cu++){ if(cu==tc_[i]||cu==dbl3[tc_[i]]) continue;
          int64_t v=W-corr[gneg(cu)]-corr[gneg(dbl3[cu])];
          if(nt<TOPK){topv[nt]=v;topc[nt]=cu;nt++;} else { int wi=0; for(int k=1;k<nt;k++) if(topv[k]>topv[wi]) wi=k; if(v<topv[wi]){topv[wi]=v;topc[wi]=cu;} } }
        for(int k=0;k<nt;k++){ uint32_t cu=topc[k], cu2=dbl3[cu]; int64_t ex=0;
          for(uint32_t y=0;y<N;y++) if(f[y]){ if(!mk2[gadd(y,cu2)] && !mk2[gadd(y,cu)]) ex+=f[y]; }
          if(ex<bestval){ uint32_t old=tc_[i]; tc_[i]=cu; int ok=fullrank(); tc_[i]=old; if(ok){bestval=ex;btype=0;bidx=i;bv=cu;} } }
      }
    }
    buildD(R,-1); memcpy(Ds,Dl,nD*4); nDs=nD;
    memset(cc,0,N*2); for(int s=0;s<S;s++) for(int k=0;k<nDs;k++) cc[gadd(syn[s],Ds[k])]++;
    for(uint32_t y=0;y<N;y++) g[y]=0; for(int k=0;k<nDs;k++) g[Ds[k]]=1;
    double pj = S<=SAMP? 1.0 : (double)SAMP/S;
    for(int j=0;j<S;j++){
      if(it-tabS[j]<tsn) continue; if(pj<1.0 && (rnd()%1000000)/1e6>pj) continue;
      for(int k=0;k<nDs;k++) cc[gadd(syn[j],Ds[k])]--;
      int64_t W0=0; for(uint32_t y=0;y<N;y++){ f[y]=cc[y]?0:w[y]; W0+=f[y]; }
      for(int k=0;k<nDs;k++) cc[gadd(syn[j],Ds[k])]++;
      correlate(f,g);
      for(uint32_t q=0;q<N;q++){ int64_t v=W0-corr[gneg(q)]; if(v<bestval || (v==bestval && (rnd()&3)==0)){
          int dup=0; for(int u=0;u<S;u++) if(syn[u]==q){dup=1;break;} if(dup) continue; bestval=v; btype=1; bidx=j; bv=q; } }
    }
    if(btype<0){ memset(tabC,0,nco*8); memset(tabS,0,S*8); continue; }
    if(btype==0){ if(bidx<t) tc_[bidx]=bv; else bc_[bidx-t]=bv; tabC[bidx]=it; } else { syn[bidx]=bv; tabS[bidx]=it; }
    int64_t u=uncov(); for(uint32_t y=0;y<N;y++) if(!mk[y]) w[y]++;
    if(u<best){ best=u; memcpy(btc,tc_,sizeof tc_); memcpy(bbc,bc_,sizeof bc_); memcpy(bsy,syn,4*S); fprintf(stderr,"it %lld unc %lld t=%.1f\n",(long long)it,(long long)u,now()-t0); }
  }
  char fn[600]; snprintf(fn,sizeof fn,"%s%s",argv[9],best==0?"":".best"); FILE*fo=fopen(fn,"w");
  fprintf(fo,"%d %d %d %d %d %d\n",t,b,a,c2,R,S); for(int i=0;i<t;i++) fprintf(fo,"%u\n",btc[i]); for(int j=0;j<b;j++) fprintf(fo,"%u\n",bbc[j]); for(int s=0;s<S;s++) fprintf(fo,"%u\n",bsy[s]); fclose(fo);
  long long size=S; for(int i=0;i<t-a;i++) size*=3; for(int j=0;j<b-c2;j++) size*=2;
  printf("%s mix t=%d b=%d a=%d c=%d R=%d s=%d size=%lld best_unc=%lld it=%lld t=%.1f\n",best==0?"FOUND":"FAIL",t,b,a,c2,R,S,size,(long long)best,(long long)it,now()-t0);
  return best==0?0:2;
}
