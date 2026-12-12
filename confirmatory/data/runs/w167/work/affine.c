#include <stdio.h>
#include <string.h>
#define N 178
#define P 179
static int chi[P];
static long long energy(int*a){long long E=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];E+=(long long)c*c;}return E;}
int main(){
 for(int i=1;i<P;i++){long long x=1;for(int j=0;j<(P-1)/2;j++)x=x*i%P;chi[i]=(x==1)?1:-1;}
 long long bestE=1000000000000LL;int bu=0,bv=0,bz=0,bmode=0;int best[N];
 for(int mode=0;mode<2;mode++){
  for(int u=1;u<P;u++){
   for(int v=0;v<P;v++){
    for(int z=-1;z<=1;z+=2){
     int s[N];
     for(int t=0;t<N;t++){
      int i = mode? t+1 : t; // mode0 start i=0, mode1 start i=1
      int idx=(u*(i+v))%P;
      s[t]= (idx==0)? z : chi[idx];
     }
     long long E=energy(s);
     if(E<bestE){bestE=E;bu=u;bv=v;bz=z;bmode=mode;memcpy(best,s,sizeof(s));
       printf("u=%d v=%d z=%d mode=%d E=%lld F=%.4f\n",u,v,z,mode,E,31684.0/(2.0*E));
     }
    }
   }
  }
 }
 printf("BEST E=%lld u=%d v=%d z=%d mode=%d F=%.4f\n",bestE,bu,bv,bz,bmode,31684.0/(2.0*bestE));
 for(int i=0;i<N;i++)putchar(best[i]>0?'+':'-');putchar('\n');
 return 0;
}
