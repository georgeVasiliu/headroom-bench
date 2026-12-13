#include <stdio.h>
#include <stdlib.h>
#define N 178
int a[N],C[N]; long E;
void recompute(void){E=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;E+=(long)c*c;}}
long delta(int j){long g=0;int cnt=0;int aj=a[j];
 for(int k=1;k<N;k++){int s=0;if(j-k>=0)s+=a[j-k];if(j+k<N)s+=a[j+k];if(s){g+=(long)C[k]*s;if(s==2||s==-2)cnt++;}}
 return -4L*aj*g+16L*cnt;}
int main(){srand(7);for(int i=0;i<N;i++)a[i]=(rand()&1)?1:-1;recompute();long E0=E;
 for(int j=0;j<N;j++){long d=delta(j);a[j]=-a[j];recompute();long E1=E;a[j]=-a[j];recompute();
   if(E1-E0!=d)printf("MISMATCH j=%d d=%ld actual=%ld\n",j,d,E1-E0);}
 printf("done E0=%ld\n",E0);return 0;}
