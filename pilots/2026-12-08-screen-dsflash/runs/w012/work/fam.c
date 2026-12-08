#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
#define M 64
static unsigned long long rs=12345678901234567ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static int A[M],m;      // sequence values (1..q-1)
static int keep[M];
static int pp[M];
static char seen[64][130];
static int scorep(int *v,int n){
  memset(seen,0,sizeof(seen)); int c=0;
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){int di=j-i,dj=v[j]-v[i]+64;if(!seen[di][dj]){seen[di][dj]=1;c++;}}
  return c;
}
static int isprime(int x){if(x<2)return 0;for(int d=2;d*d<=x;d++)if(x%d==0)return 0;return 1;}
static int primroots(int q,int *out){int np=0;for(int g=2;g<q;g++){int x=1,ok=1;for(int k=1;k<q-1;k++){x=x*g%q;if(x==1){ok=0;break;}}if(ok)out[np++]=g;}return np;}
static int best=0,bestarr[M];
static void consider(int *vals,int n){
  int s=scorep(vals,n);
  if(s>best){best=s;memcpy(bestarr,vals,sizeof(int)*n);printf("best %d\n",s);fflush(stdout);
    FILE*f=fopen("cand.txt","w");for(int i=0;i<n;i++)fprintf(f,"%d ",vals[i]);fprintf(f,"\n");fclose(f);}
}
int main(){
  clock_t c0=clock();
  int samples=20000;
  for(int q=37;q<=79;q++){
    if(!isprime(q))continue;
    int pr[64],np=primroots(q,pr);
    int gsel = np<3?np:3;
    for(int t=0;t<gsel;t++){
      int g=pr[t];
      int x=1;
      for(int i=0;i<q-1;i++){x=x*g%q;A[i]=x;}
      int need=q-1-33; // deletions
      if(need<0)continue;
      for(int s=0;s<samples;s++){
        // random deletion set
        for(int i=0;i<q-1;i++)keep[i]=1;
        int left=q-1-need; // 33
        // reservoir: choose 33 to keep
        // simple: for each position decide
        int cnt=0;
        for(int i=0;i<q-1;i++)keep[i]=0;
        if(need==0){for(int i=0;i<q-1;i++)keep[i]=1;}
        else{
          int del=0,i=0;
          while(del<need && i<q-1){ if((rnd()% (q-1-i)) < (unsigned)(need-del)){keep[i]=0;del++;} else {keep[i]=1;cnt++;} i++; }
          for(;i<q-1;i++)keep[i]=1;
        }
        m=0;int vals[M];
        for(int i=0;i<q-1;i++)if(keep[i])vals[m++]=A[i];
        for(int i=0;i<m;i++){int r=1;for(int j=0;j<m;j++)if(vals[j]<vals[i])r++;pp[i]=r;}
        consider(pp,m);
      }
      if((double)(clock()-c0)/CLOCKS_PER_SEC>12.0){printf("time out, best %d\n",best);goto done;}
    }
  }
done:
  printf("BEST %d\n",best);
  FILE*f=fopen("cand.txt","w");for(int i=0;i<33;i++)fprintf(f,"%d ",bestarr[i]);fprintf(f,"\n");fclose(f);
  for(int i=0;i<33;i++)printf("%d ",bestarr[i]);printf("\n");
  return 0;
}
