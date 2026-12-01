#include <stdio.h>
#include <stdlib.h>
int p, D, NP, ID, P0; long long cnt[1000]; long long pref=0;
unsigned char diag[1001][1001];
void dfs(int n){
  if(n==P0){ if((pref++)%NP!=ID) return; }
  if(n>=P0) cnt[n]++;
  if(n==D) return;
  unsigned char *e=diag[n]; unsigned int mask=1; int E=0;
  unsigned char ps[1001]; ps[0]=0;
  for(int k=0;k<n;k++){E+=e[k]; if(E>=p)E-=p; ps[k+1]=E; mask|=1u<<E;}
  unsigned char *f=diag[n+1];
  for(int x=1;x<p;x++){ if(mask>>x&1) continue;
    for(int k=0;k<=n;k++){int v=x-ps[k]; if(v<0)v+=p; f[k]=v;}
    dfs(n+1);
  }
}
int main(int argc,char**argv){p=atoi(argv[1]);D=atoi(argv[2]);NP=atoi(argv[3]);ID=atoi(argv[4]);P0=atoi(argv[5]);
  diag[1][0]=1; dfs(1);
  for(int n=P0;n<=D;n++) printf("%d %lld\n",n,cnt[n]);
}
