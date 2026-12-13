#include <stdio.h>
#include <stdlib.h>
#define N 178
int a[N],C[N]; long E;
void recompute(void){E=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;E+=(long)c*c;}}
void deltas(int *D){for(int j=0;j<N;j++){int m=j<N-1-j?j:N-1-j;int g=0,c2=0,k;
 const signed char*pl=(signed char*)a+j-1,*pr=(signed char*)a+j+1;
 for(k=1;k<=m;k++){int x=*pl--,y=*pr++;g+=C[k]*(x+y);c2+=(x==y);}
 if(j>m){for(k=m+1;k<=j;k++)g+=C[k]*a[j-k];}else{for(k=m+1;k<N-j;k++)g+=C[k]*a[j+k];}
 D[j]=-4*a[j]*g+16*c2+4*(j>m?2*j-(N-1):(N-1)-2*j);}}
void apply(int j,int dj){int aj=a[j];for(int k=1;k<N;k++){int s=0;if(j-k>=0)s+=a[j-k];if(j+k<N)s+=a[j+k];C[k]+=-2*aj*s;}a[j]=-aj;E+=dj;}
int main(){
 /* legendre mod 179 */
 int p=179; a[0]=1; /* a_i for i=1..178 : chi(i) */
 for(int i=1;i<=178;i++){int qr=0;for(int x=1;x<p;x++)if((x*x)%p==i){qr=1;break;} a[i-1]=qr?1:-1;}
 recompute(); printf("Legendre178 E=%ld F=%.3f\n",E,178.0*178.0/(2.0*E));
 /* incremental consistency test */
 srand(5); for(int i=0;i<N;i++)a[i]=(rand()&1)?1:-1; recompute();
 long E0=E; int D[N];
 for(int t=0;t<20000;t++){deltas(D);int j=rand()%N;apply(j,D[j]);}
 long Ei=E; recompute(); printf("incr=%ld exact=%ld %s\n",Ei,E,Ei==E?"OK":"BAD");
 return 0;}
