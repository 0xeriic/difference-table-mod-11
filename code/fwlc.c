#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define MX 1201
int p, N, E, TAU, NP, ID, P0; long long pref=0;
static unsigned char diag[MX][MX]; static unsigned char w[MX]; static unsigned char PS[MX][MX];
long long leaves=0, fails=0, runs=0; int maxLC=0; long long hist[MX];
unsigned long long lasth=0; int inv[64];
int bm(const unsigned char *s,int n){
  static int C[MX],B[MX],T[MX]; memset(C,0,sizeof(int)*(n+1)); memset(B,0,sizeof(int)*(n+1));
  C[0]=B[0]=1; int L=0,m=1,b=1;
  for(int i=0;i<n;i++){
    int d=s[i]; for(int j=1;j<=L;j++) d=(d+C[j]*s[i-j])%p;
    if(d==0){m++;continue;}
    int coef=d*inv[b]%p;
    if(2*L<=i){ memcpy(T,C,sizeof(int)*(n+1));
      for(int j=m;j<=n;j++) C[j]=(C[j]-coef*B[j-m]%p+p*p)%p;
      L=i+1-L; memcpy(B,T,sizeof(int)*(n+1)); b=d; m=1;}
    else { for(int j=m;j<=n;j++) C[j]=(C[j]-coef*B[j-m]%p+p*p)%p; m++; }
  }
  return L;
}
void leaf(void){
  leaves++;
  unsigned long long h=1469598103934665603ULL;
  for(int i=0;i<N-E;i++){h^=w[i]; h*=1099511628211ULL;}
  if(h==lasth) return;
  lasth=h; runs++;
  int Lw=N-E-TAU; int lc=bm(w+TAU,Lw);
  if(2*lc>=Lw){ fails++; if(fails<10) fprintf(stderr,"FAIL lc=%d\n",lc); return; }
  if(lc>maxLC) maxLC=lc; hist[lc]++;
}
void dfs(int n){
  if(n==P0){ if((pref++)%NP!=ID) return; }
  if(n==N){ leaf(); return; }
  unsigned char *e=diag[n]; unsigned int mask=1; int Es=0;
  unsigned char *ps=PS[n]; ps[0]=0;
  for(int k=0;k<n;k++){Es+=e[k]; if(Es>=p)Es-=p; ps[k+1]=Es; mask|=1u<<Es;}
  unsigned char *f=diag[n+1];
  for(int x=1;x<p;x++){ if(mask>>x&1) continue;
    for(int k=0;k<=n;k++){int v=x-ps[k]; if(v<0)v+=p; f[k]=v;}
    w[n]=x; dfs(n+1);
  }
}
int main(int argc,char**argv){p=atoi(argv[1]);N=atoi(argv[2]);E=atoi(argv[3]);TAU=atoi(argv[4]);NP=atoi(argv[5]);ID=atoi(argv[6]);P0=atoi(argv[7]);
  for(int a=1;a<p;a++) for(int b=1;b<p;b++) if(a*b%p==1) inv[a]=b;
  diag[1][0]=1; w[0]=1; dfs(1);
  printf("leaves %lld runs %lld fails %lld maxLC %d\n",leaves,runs,fails,maxLC);
  for(int i=0;i<MX;i++) if(hist[i]) printf("LC %d %lld\n",i,hist[i]);
}
