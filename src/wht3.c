// wht3.c — ternary matrix-method covering codes by weighted tabu search over (H, S),
// with candidate moves scored over all 3^m values at once by Fourier transforms on Z_3^m
// (exact arithmetic in Z[w], w = exp(2 pi i/3), w^2 = -1 - w).
//   C = { x in F3^n : Hx in S },  |C| = |S| 3^(n-m), covering radius <= R iff S + D = F3^m,
//   D = { sum_{i in T} a_i h_i : |T| <= R, a_i in {1,2} }   (H of rank m).
// Syndrome replacements are scored exactly. Column replacements add c+B and 2c+B; they are
// ranked by the inclusion-exclusion approximation W - corr(c) - corr(2c) and the best few
// are then scored exactly.
// usage: wht3 n R m s seed seconds outfile [initcert]
// certificate: "n m R s 3", n columns (base-3 integers, digit j = row j), s syndromes.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <sys/time.h>
#include <math.h>
typedef double i128;
static double now(void){struct timeval tv;gettimeofday(&tv,0);return tv.tv_sec+tv.tv_usec*1e-6;}
static uint64_t rs; static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static int n,R,m,S; static uint32_t N; static uint32_t p3[24];
static uint32_t col[64], syn[8192];
static int64_t *w; static uint8_t *mk,*mk2; static uint32_t *Dl; static int nD; static uint8_t *inD;
static uint16_t *addLo; static int half, LOW; static uint32_t LOWN;   // add table on low digits
static uint32_t *dbl;  // 2*x
static inline uint32_t add3(uint32_t x,uint32_t y){
  uint32_t xl=x%LOWN, xh=x/LOWN, yl=y%LOWN, yh=y/LOWN;
  return addLo[xl*LOWN+yl] + LOWN*addLo[xh*LOWN+yh];
}
static inline uint32_t neg3(uint32_t x){ return dbl[x]; }
static void rec(int start,int left,uint32_t acc,int skip){ if(!inD[acc]){inD[acc]=1; Dl[nD++]=acc;} if(!left) return;
  for(int i=start;i<n;i++) if(i!=skip){ rec(i+1,left-1,add3(acc,col[i]),skip); rec(i+1,left-1,add3(acc,dbl[col[i]]),skip);} }
static void buildD(int r,int skip){ for(int k=0;k<nD;k++) inD[Dl[k]]=0; nD=0; rec(0,r,0,skip); }
static int rank3(void){ // Gaussian elimination over F3 on columns as digit vectors
  int M[64][24]; for(int i=0;i<n;i++){ uint32_t v=col[i]; for(int j=0;j<m;j++){ M[i][j]=v%3; v/=3; } }
  int r=0; for(int j=0;j<m && r<n;j++){ int p=-1; for(int i=r;i<n;i++) if(M[i][j]){p=i;break;} if(p<0) continue;
    for(int k=0;k<m;k++){int t=M[r][k];M[r][k]=M[p][k];M[p][k]=t;}
    int inv = M[r][j]==1?1:2; for(int k=0;k<m;k++) M[r][k]=(M[r][k]*inv)%3;
    for(int i=0;i<n;i++) if(i!=r && M[i][j]){ int f=M[i][j]; for(int k=0;k<m;k++) M[i][k]=((M[i][k]-f*M[r][k])%3+3)%3; }
    r++; }
  return r;
}
// Fourier transform over Z_3^m on pairs (a,b) = a + b w, in place
static i128 *Fa,*Fb,*Ga,*Gb;
static void ft(i128*a,i128*b){
  for(uint32_t h=1;h<N;h*=3) for(uint32_t i=0;i<N;i+=3*h) for(uint32_t j=i;j<i+h;j++){
    i128 a0=a[j],b0=b[j],a1=a[j+h],b1=b[j+h],a2=a[j+2*h],b2=b[j+2*h];
    // X0 = x0+x1+x2 ; X1 = x0 + w x1 + w^2 x2 ; X2 = x0 + w^2 x1 + w x2
    // w*(a,b) = (-b, a-b) ; w^2*(a,b) = (b-a, -a)
    i128 w1a=-b1, w1b=a1-b1, w2a1=b1-a1, w2b1=-a1;
    i128 w1a2=-b2, w1b2=a2-b2, w2a2=b2-a2, w2b2=-a2;
    a[j]=a0+a1+a2; b[j]=b0+b1+b2;
    a[j+h]=a0+w1a+w2a2; b[j+h]=b0+w1b+w2b2;
    a[j+2*h]=a0+w2a1+w1a2; b[j+2*h]=b0+w2b1+w1b2;
  }
}
// corr[c] = sum_y f(y) g(y+c)  for all c   (f,g real integer arrays)
static int64_t *corr;
static void correlate(const int64_t*f,const int64_t*g){
  for(uint32_t y=0;y<N;y++){ Fa[y]=f[y]; Fb[y]=0; Ga[y]=g[y]; Gb[y]=0; }
  ft(Fa,Fb); ft(Ga,Gb);
  // H(chi) = F(-chi) G(chi)
  for(uint32_t x=0;x<N;x++){ uint32_t nx=neg3(x); if(nx<x) continue;
    i128 fa=Fa[nx],fb=Fb[nx],ga=Ga[x],gb=Gb[x]; i128 ha=fa*ga-fb*gb, hb=fa*gb+fb*ga-fb*gb;
    i128 fa2=Fa[x],fb2=Fb[x],ga2=Ga[nx],gb2=Gb[nx]; i128 ha2=fa2*ga2-fb2*gb2, hb2=fa2*gb2+fb2*ga2-fb2*gb2;
    Fa[x]=ha; Fb[x]=hb; if(nx!=x){ Fa[nx]=ha2; Fb[nx]=hb2; } }
  ft(Fa,Fb);
  for(uint32_t c=0;c<N;c++){ uint32_t nc=neg3(c); corr[c]=(int64_t)llround(Fa[nc]/(double)N); }
}
static int64_t uncov_count(void){ buildD(R,-1); memset(mk,0,N); for(int s=0;s<S;s++) for(int k=0;k<nD;k++) mk[add3(syn[s],Dl[k])]=1;
  int64_t u=0; for(uint32_t y=0;y<N;y++) if(!mk[y]) u++; return u; }
static uint32_t *Dsave,*Dsave2; static int nDs,nDs2;
int main(int argc,char**argv){
  if(argc<8){fprintf(stderr,"usage: wht3 n R m s seed seconds outfile [initcert]\n");return 1;}
  n=atoi(argv[1]);R=atoi(argv[2]);m=atoi(argv[3]);S=atoi(argv[4]); rs=strtoull(argv[5],0,10)*0x9E3779B97F4A7C15ULL+13; double tl=atof(argv[6]);
  p3[0]=1; for(int i=1;i<24;i++) p3[i]=p3[i-1]*3; N=p3[m];
  LOW=(m+1)/2; LOWN=p3[LOW];
  addLo=malloc(sizeof(uint16_t)*LOWN*LOWN);
  for(uint32_t x=0;x<LOWN;x++) for(uint32_t y=0;y<LOWN;y++){ uint32_t r=0,a=x,b=y; for(int i=0;i<LOW;i++){ r+=((a%3+b%3)%3)*p3[i]; a/=3; b/=3; } addLo[x*LOWN+y]=r; }
  dbl=malloc(N*4); for(uint32_t x=0;x<N;x++){ uint32_t r=0,a=x; for(int i=0;i<m;i++){ r+=((2*(a%3))%3)*p3[i]; a/=3; } dbl[x]=r; }
  w=malloc(N*8); mk=malloc(N); mk2=malloc(N); Dl=malloc(N*4); inD=calloc(N,1); Dsave=malloc(N*4); Dsave2=malloc(N*4);
  Fa=malloc(N*sizeof(i128)); Fb=malloc(N*sizeof(i128)); Ga=malloc(N*sizeof(i128)); Gb=malloc(N*sizeof(i128)); corr=malloc(N*8);
  int64_t *f=malloc(N*8), *g=malloc(N*8); uint16_t *cc=malloc(N*2);
  for(uint32_t y=0;y<N;y++) w[y]=1;
  if(argc>8){ FILE*fi=fopen(argv[8],"r"); int a,m0,c,s0f,e; if(fscanf(fi,"%d %d %d %d %d",&a,&m0,&c,&s0f,&e)!=5) return 3;
    for(int i=0;i<n;i++) if(fscanf(fi,"%u",&col[i])!=1) return 3;
    uint32_t tmp[8192]; int s0=0; uint32_t v; while(s0<s0f && fscanf(fi,"%u",&v)==1) tmp[s0++]=v; fclose(fi);
    if(m0==m-1){ // lift: append a random row; S x {0,1,2}
      do { for(int i=0;i<n;i++) col[i]=col[i]%p3[m-1] + (uint32_t)(rnd()%3)*p3[m-1]; } while(rank3()<m);
      int k=0; for(int j=0;j<s0;j++) for(uint32_t t=0;t<3;t++) tmp[s0+k++]=tmp[j]+t*p3[m-1];
      for(int j=0;j<k;j++) tmp[j]=tmp[s0+j]; s0=k; }
    // random order, keep S of them
    for(int j=s0-1;j>0;j--){ int r=rnd()%(j+1); uint32_t t=tmp[j]; tmp[j]=tmp[r]; tmp[r]=t; }
    int ss=0; for(int j=0;j<s0 && ss<S;j++) syn[ss++]=tmp[j];
    while(ss<S){ uint32_t v=rnd()%N; int dup=0; for(int u=0;u<ss;u++) if(syn[u]==v){dup=1;break;} if(!dup) syn[ss++]=v; } }
  else { do { for(int i=0;i<n;i++){ do col[i]=rnd()%N; while(!col[i]); } } while(rank3()<m); for(int s=0;s<S;s++){ uint32_t v; int dup; do{ v=rnd()%N; dup=0; for(int u=0;u<s;u++) if(syn[u]==v){dup=1;break;} }while(dup); syn[s]=v; } }
  int64_t *tabuC=calloc(n,8), *tabuS=calloc(S,8); int tc=2+n/4, ts=2+S/4; int TOPK=6;
  int64_t best=uncov_count(); double t0=now(); int64_t it=0;
  static uint32_t bcol[64], bsyn[8192]; memcpy(bcol,col,sizeof col); memcpy(bsyn,syn,sizeof(uint32_t)*S);
  fprintf(stderr,"n=%d R=%d m=%d s=%d N=%u start unc=%lld\n",n,R,m,S,N,(long long)best);
  while(best>0 && now()-t0<tl){
    it++;
    int64_t bestval=INT64_MAX; int btype=-1,bidx=-1; uint32_t bval=0;
    // ---- column moves ----
    for(int i=0;i<n;i++){
      if(it-tabuC[i]<tc) continue;
      buildD(R,i); memcpy(Dsave,Dl,nD*4); nDs=nD;
      buildD(R-1,i); memcpy(Dsave2,Dl,nD*4); nDs2=nD;
      memset(mk,0,N); for(int s=0;s<S;s++) for(int k=0;k<nDs;k++) mk[add3(syn[s],Dsave[k])]=1;
      memset(mk2,0,N); for(int s=0;s<S;s++) for(int k=0;k<nDs2;k++) mk2[add3(syn[s],Dsave2[k])]=1;
      int64_t W=0; for(uint32_t y=0;y<N;y++){ f[y]= mk[y]?0:w[y]; W+=f[y]; g[y]=mk2[y]; }
      // y covered by c+B iff y - c in B  -> sum_y f(y) g(y - c) = corr[-c]
      correlate(f,g);
      // approx score
      int64_t topv[8]; uint32_t topc[8]; int nt=0;
      for(uint32_t c=1;c<N;c++){ if(c==col[i]||c==dbl[col[i]]) continue;
        int64_t v = W - corr[neg3(c)] - corr[neg3(dbl[c])];
        if(nt<TOPK){ topv[nt]=v; topc[nt]=c; nt++; } else { int wi=0; for(int k=1;k<nt;k++) if(topv[k]>topv[wi]) wi=k; if(v<topv[wi] || (v==topv[wi] && (rnd()&1))){ topv[wi]=v; topc[wi]=c; } } }
      for(int k=0;k<nt;k++){ uint32_t c=topc[k], c2=dbl[c];
        // exact: uncovered weight = sum over y with f>0 and y-c not in B and y-2c not in B
        int64_t ex=0; for(uint32_t y=0;y<N;y++) if(f[y]){ if(!mk2[add3(y,c2)] && !mk2[add3(y,c)]) ex+=f[y]; } // y - c = y + 2c
        if(ex<bestval){ uint32_t old=col[i]; col[i]=c; int ok=rank3()==m; col[i]=old; if(ok){ bestval=ex; btype=0; bidx=i; bval=c; } }
      }
    }
    // ---- syndrome moves ----
    buildD(R,-1); memcpy(Dsave,Dl,nD*4); nDs=nD;
    memset(cc,0,N*2); for(int s=0;s<S;s++) for(int k=0;k<nDs;k++) cc[add3(syn[s],Dsave[k])]++;
    for(uint32_t y=0;y<N;y++) g[y]=0; for(int k=0;k<nDs;k++) g[Dsave[k]]=1;
    int SAMP = getenv("SAMP")? atoi(getenv("SAMP")) : 12; double pj = S<=SAMP? 1.0 : (double)SAMP/S;
    for(int j=0;j<S;j++){
      if(it-tabuS[j]<ts) continue;
      if(pj<1.0 && (rnd()%1000000)/1e6 > pj) continue;
      for(int k=0;k<nDs;k++) cc[add3(syn[j],Dsave[k])]--;
      int64_t W0=0; for(uint32_t y=0;y<N;y++){ f[y]= cc[y]?0:w[y]; W0+=f[y]; }
      for(int k=0;k<nDs;k++) cc[add3(syn[j],Dsave[k])]++;
      correlate(f,g);   // corr[c] = sum_y f(y) 1_D(y+c); s' covers y iff y - s' in D -> corr[-s']
      for(uint32_t c=0;c<N;c++){ int64_t v=W0-corr[neg3(c)]; if(v<bestval || (v==bestval && (rnd()&3)==0)){
          int dup=0; for(int t=0;t<S;t++) if(syn[t]==c){dup=1;break;} if(dup) continue; bestval=v; btype=1; bidx=j; bval=c; } }
    }
    if(btype<0){ memset(tabuC,0,n*8); memset(tabuS,0,S*8); continue; }
    if(btype==0){ col[bidx]=bval; tabuC[bidx]=it; } else { syn[bidx]=bval; tabuS[bidx]=it; }
    int64_t u=uncov_count();
    for(uint32_t y=0;y<N;y++) if(!mk[y]) w[y]++;
    if(u<best){ best=u; memcpy(bcol,col,sizeof col); memcpy(bsyn,syn,sizeof(uint32_t)*S); fprintf(stderr,"it %lld unc %lld t=%.1f\n",(long long)it,(long long)u,now()-t0); }
  }
  if(best==0){ FILE*fo=fopen(argv[7],"w"); fprintf(fo,"%d %d %d %d 3\n",n,m,R,S);
    for(int i=0;i<n;i++) fprintf(fo,"%u\n",col[i]); for(int s=0;s<S;s++) fprintf(fo,"%u\n",syn[s]); fclose(fo);
    long long size=S; for(int i=0;i<n-m;i++) size*=3;
    printf("FOUND q=3 n=%d R=%d m=%d s=%d size=%lld it=%lld t=%.1f\n",n,R,m,S,size,(long long)it,now()-t0); return 0; }
  { char fn[600]; snprintf(fn,sizeof fn,"%s.best",argv[7]); FILE*fo=fopen(fn,"w"); fprintf(fo,"%d %d %d %d 3\n",n,m,R,S);
    for(int i=0;i<n;i++) fprintf(fo,"%u\n",bcol[i]); for(int s2=0;s2<S;s2++) fprintf(fo,"%u\n",bsyn[s2]); fclose(fo); }
  printf("FAIL q=3 n=%d R=%d m=%d s=%d best_unc=%lld it=%lld t=%.1f\n",n,R,m,S,(long long)best,(long long)it,now()-t0); return 2;
}
