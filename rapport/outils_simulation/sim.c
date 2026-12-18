// Miroir fidele de main.m / cc_encode.m / viterbi_decode.m (une trame = encode, BPSK, AWGN, LLR, Viterbi)
#include <stdint.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
typedef struct { int S, m, ns; int next[256][2]; int out[256][2]; } Trel;
static uint64_t st[4];
static inline uint64_t rotl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
static uint64_t nxt64(void){uint64_t r=rotl(st[1]*5,7)*9,t=st[1]<<17;st[2]^=st[0];st[3]^=st[1];st[1]^=st[2];st[0]^=st[3];st[2]^=t;st[3]=rotl(st[3],45);return r;}
static void seed(uint64_t s){for(int i=0;i<4;i++){s+=0x9e3779b97f4a7c15ULL;uint64_t z=s;z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;z=(z^(z>>27))*0x94d049bb133111ebULL;st[i]=z^(z>>31);}}
static double unif(void){return ((nxt64()>>11)+0.5)*(1.0/9007199254740992.0);}
static double gauss(void){static int has=0;static double sp;if(has){has=0;return sp;}double u=unif(),v=unif(),r=sqrt(-2*log(u));sp=r*sin(2*M_PI*v);has=1;return r*cos(2*M_PI*v);}

static void mk(Trel*t,int S,int m,int ns,const int*nx,const int*ou){t->S=S;t->m=m;t->ns=ns;for(int s=0;s<S;s++)for(int e=0;e<2;e++){t->next[s][e]=nx[2*s+e];t->out[s][e]=ou[2*s+e];}}

// cc_encode : K bits -> ns*(K+m) bits, fermeture : entree = (nextStates(etat,0) >= 2^(m-1))
static void encode(const Trel*t,const uint8_t*u,int K,uint8_t*c){
  int etat=0,L=K+t->m;
  for(int l=0;l<L;l++){
    int e = l<K ? u[l] : (t->next[etat][0] >= (1<<(t->m-1)));
    int o=t->out[etat][e];
    for(int b=0;b<t->ns;b++) c[l*t->ns+b]=(o>>(t->ns-1-b))&1;
    etat=t->next[etat][e];
  }
}
// viterbi_decode : meme boucle, meme regle de departage (> strict), remontee depuis l'etat 0
static float M0[256],M1[256];
static uint8_t PS[2000][256],PE[2000][256];
static void viterbi(const Trel*t,const float*y,int L,uint8_t*u){
  int S=t->S,ns=t->ns;
  float xb[256][2][4];
  for(int s=0;s<S;s++)for(int e=0;e<2;e++)for(int b=0;b<ns;b++)xb[s][e][b]=1-2*((t->out[s][e]>>(ns-1-b))&1);
  float*cur=M0,*nx=M1;
  for(int s=0;s<S;s++)cur[s]=-INFINITY; cur[0]=0;
  for(int l=0;l<L;l++){
    for(int s=0;s<S;s++)nx[s]=-INFINITY;
    for(int s=0;s<S;s++)for(int e=0;e<2;e++){
      float cand=cur[s]; for(int b=0;b<ns;b++)cand+=xb[s][e][b]*y[l*ns+b];
      int n=t->next[s][e];
      if(cand>nx[n]){nx[n]=cand;PS[l][n]=s;PE[l][n]=e;}
    }
    float*tmp=cur;cur=nx;nx=tmp;
  }
  int etat=0;
  for(int l=L-1;l>=0;l--){u[l]=PE[l][etat];etat=PS[l][etat];}
}
// une trame : renvoie nb de bits faux sur les K bits d'info
static uint8_t U[4096],V[4096],C[8192],R[4096];
static float Y[8192];
// point (Eb/N0) : tant que bitErr<nbrErreur && pqt*K<nbrBitMax
// crc: ng>0 -> CRC(g) avant le code (encode avec te, decode avec td)
void run_point(int S,int m,int ns,const int*nx,const int*ou, int Sd,int md,const int*nxd,const int*oud,
               int K,int ng,const int*g,double sigma2,int nbrErreur,double nbrBitMax,uint64_t sd,
               double*bitErr_o,double*pqtErr_o,double*pqt_o){
  Trel te,td; mk(&te,S,m,ns,nx,ou); mk(&td,Sd,md,ns,nxd,oud); seed(sd);
  int m1= ng>0? ng-1:0;
  double bitErr=0,pqtErr=0,pqt=0; double sg=sqrt(sigma2);
  while(bitErr<nbrErreur && pqt*K<nbrBitMax){
    pqt++;
    for(int i=0;i<K;i++)U[i]=nxt64()>>63;
    int Kin=K;
    if(m1>0){ // crc_encode : reste de u(x)x^m1 par g(x)
      static uint8_t reg[4096]; memcpy(reg,U,K); memset(reg+K,0,m1);
      for(int i=0;i<K;i++) if(reg[i]) for(int j=0;j<=m1;j++) reg[i+j]^=g[j];
      memcpy(V,U,K); memcpy(V+K,reg+K,m1); Kin=K+m1;
    } else memcpy(V,U,K);
    encode(&te,V,Kin,C);
    int N=(Kin+m)*ns;
    for(int i=0;i<N;i++){double x=1-2*C[i]; double yv=x+sg*gauss(); Y[i]=(float)(2*yv/sigma2);}
    int L=N/ns; viterbi(&td,Y,L,R); int Kd=L-md;
    int BE=0;
    if(m1==0){ for(int i=0;i<K;i++)BE+=(U[i]!=R[i]); }
    else { // v = conv(q,g) mod 2 ; u_rec = v(1:K)
      for(int i=0;i<K;i++){int v=0; for(int j=0;j<=m1;j++) if(i-j>=0&&i-j<Kd) v^=R[i-j]&g[j]; BE+=(U[i]!=v);} }
    bitErr+=BE; pqtErr+=(BE>0);
  }
  *bitErr_o=bitErr;*pqtErr_o=pqtErr;*pqt_o=pqt;
}
