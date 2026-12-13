#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define MX 128
static int best=0,bestp[33];
static int scorep(int *pp,int n){
  static uint64_t bs[34]; memset(bs,0,sizeof(bs)); int c=0;
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){int di=j-i,dj=pp[j]-pp[i]+32;int idx=di*65+dj;uint64_t m=1ULL<<(idx&63);if(!(bs[idx>>6]&m)){bs[idx>>6]|=m;c++;}}
  return c;
}
static void consider(int *pp,int n){
  if(n!=33)return;
  int c=scorep(pp,n);
  if(c>best){best=c;memcpy(bestp,pp,sizeof(bestp));printf("best %d\n",c);fflush(stdout);}
}
static int isprime(int x){if(x<2)return 0;for(int d=2;d*d<=x;d++)if(x%d==0)return 0;return 1;}
int main(){
  int A[MX];
  for(int q=37;q<=127;q++){
    if(!isprime(q))continue;
    for(int g=2;g<q;g++){
      int x=1,ok=1;for(int k=1;k<q-1;k++){x=x*g%q;if(x==1){ok=0;break;}}if(!ok)continue;
      x=1; for(int i=0;i<q-1;i++){x=x*g%q;A[i]=x;}
      int n=q-1; int need=n-33; if(need<0)continue;
      // pattern 1: delete t smallest values + s largest values, t+s=need
      for(int t=0;t<=need;t++){
        int s=need-t;
        int keep[MX],m=0,pp[MX];
        for(int i=0;i<n;i++){int v=A[i]; if(v<=t||v>q-1-s)continue; keep[m++]=v;}
        if(m!=33)continue;
        for(int i=0;i<m;i++){int r=1;for(int j=0;j<m;j++)if(keep[j]<keep[i])r++;pp[i]=r;}
        consider(pp,m);
      }
      // pattern 2: delete first t rows + last s rows
      for(int t=0;t<=need;t++){
        int s=need-t;
        int keep[MX],m=0,pp[MX];
        for(int i=t;i<n-s;i++)keep[m++]=A[i];
        if(m!=33)continue;
        for(int i=0;i<m;i++){int r=1;for(int j=0;j<m;j++)if(keep[j]<keep[i])r++;pp[i]=r;}
        consider(pp,m);
      }
      // pattern 3: delete arithmetic-progression rows (step d) mixed with ends
      for(int step=2;step<=6;step++){
        int keep[MX],m=0,pp[MX];
        for(int i=0;i<n;i++){ if(i%step==0)continue; keep[m++]=A[i]; }
        if(m<33)continue;
        // if more than 33, delete from front
        int extra=m-33;
        int k2=0,pp2[MX];
        for(int i=extra;i<m;i++)pp2[k2++]=keep[i];
        for(int i=0;i<k2;i++){int r=1;for(int j=0;j<k2;j++)if(pp2[j]<pp2[i])r++;pp[i]=r;}
        consider(pp,k2);
      }
    }
  }
  printf("BEST %d\n",best);
  FILE*f=fopen("patbest.txt","w");for(int i=0;i<33;i++)fprintf(f,"%d ",bestp[i]);fprintf(f,"\n");fclose(f);
  for(int i=0;i<33;i++)printf("%d ",bestp[i]);printf("\n");
  return 0;
}
