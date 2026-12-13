#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define NM 256
int n=20,a[NM+2],C[NM+2],R[NM+2],S[NM+2];
int energy(int *v){int e=0;for(int k=1;k<n;k++){int c=0;for(int i=1;i+k<=n;i++)c+=v[i]*v[i+k];e+=c*c;}return e;}
int main(){
  srand(7);
  for(int trial=0;trial<1000;trial++){
    n = 5 + rand()%20;
    for(int i=1;i<=n;i++)a[i]=(rand()&1)?1:-1;
    for(int k=1;k<n;k++){int c=0;for(int i=1;i+k<=n;i++)c+=a[i]*a[i+k];C[k]=c;}
    for(int i=1;i<=n;i++){R[i]=0;S[i]=0;}
    for(int d=1;d<n;d++){int cd=C[d],nd=n-d;
      for(int i=1;i<=nd;i++)R[i]+=cd*a[i+d];
      for(int i=d+1;i<=n;i++)R[i]+=cd*a[i-d];
      for(int i=d+1;i<=nd;i++)S[i]+=a[i+d]*a[i-d];}
    int E0=energy(a);
    for(int i=1;i<=n;i++){
      int lo=(i-1<n-i)?i-1:n-i; int cnt=(lo+S[i])>>1;
      int u=2*i-n-1; if(u<0)u=-u;
      int d=-4*a[i]*R[i]+4*u+16*cnt;
      a[i]=-a[i]; int E1=energy(a); a[i]=-a[i];
      if(E1-E0!=d){printf("MISMATCH n=%d i=%d dE=%d actual=%d\n",n,i,d,E1-E0);return 1;}
    }
  }
  printf("dE formula OK\n"); return 0;
}
