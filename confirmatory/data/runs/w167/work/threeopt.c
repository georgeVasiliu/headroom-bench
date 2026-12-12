#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 178
#define OFF N
#define ASZ (3*N+10)
static int a[N], C[N], bestA[N];
static long long bestE; static clock_t tstart; static double timelimit;
static long long energy(int*arr){long long E=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=arr[i]*arr[i+k];E+=(long long)c*c;}return E;}
static void build_ext(int*arr,int*ext){for(int i=0;i<ASZ;i++)ext[i]=0;for(int i=0;i<N;i++)ext[OFF+i]=arr[i];}
static void compute_C(void){for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;}}
static inline long long ds(int*CC,int*ext,int j){long long dE=0;int aj=ext[OFF+j];for(int k=1;k<N;k++){int t=ext[OFF+j+k]+ext[OFF+j-k];int dc=-2*aj*t;dE+=2LL*CC[k]*dc+(long long)dc*dc;}return dE;}
static void save_best(void){FILE*f=fopen("/work/best.txt","w");if(!f)return;for(int i=0;i<N;i++)fputc(bestA[i]>0?'+':'-',f);fputc('\n',f);fclose(f);FILE*g=fopen("/work/bestE.txt","w");if(g){fprintf(g,"%lld\n",bestE);fclose(g);}}
static int read_best(void){FILE*f=fopen("/work/best.txt","r");if(!f)return 0;int n=0,ch;while((ch=fgetc(f))!=EOF&&n<N){if(ch=='+')bestA[n++]=1;else if(ch=='-')bestA[n++]=-1;}fclose(f);return n==N;}
int main(int argc,char**argv){
 timelimit=argc>1?atof(argv[1]):2.5; tstart=clock();
 if(!read_best())return 1; bestE=energy(bestA); memcpy(a,bestA,sizeof(a)); compute_C(); long long E=bestE;
 int rounds=0;
 while((double)(clock()-tstart)/CLOCKS_PER_SEC<timelimit){
   rounds++;
   int aext[ASZ],a1[N],a2[N],C1[N],C2[N],a1e[ASZ],a2e[ASZ];
   build_ext(a,aext);
   long long bestd=0; int bi=-1,bj=-1,bk=-1;
   for(int i=0;i<N;i++){
     int dCi[N]; int ai=a[i]; long long dEi=0;
     for(int k=1;k<N;k++){int t=aext[OFF+i+k]+aext[OFF+i-k];int dc=-2*ai*t;dCi[k]=dc;dEi+=2LL*C[k]*dc+(long long)dc*dc;}
     for(int k=1;k<N;k++)C1[k]=C[k]+dCi[k];
     memcpy(a1,a,sizeof(a)); a1[i]=-a[i]; build_ext(a1,a1e);
     for(int j=i+1;j<N;j++){
       long long dEj=ds(C1,a1e,j);
       int dCj[N]; int aj=a1[j];
       for(int k=1;k<N;k++){int t=a1e[OFF+j+k]+a1e[OFF+j-k];int dc=-2*aj*t;dCj[k]=dc;}
       for(int k=1;k<N;k++)C2[k]=C1[k]+dCj[k];
       memcpy(a2,a1,sizeof(a)); a2[j]=-a1[j]; build_ext(a2,a2e);
       for(int k=j+1;k<N;k++){
         long long dEk=ds(C2,a2e,k);
         long long tot=dEi+dEj+dEk;
         if(tot<bestd){bestd=tot;bi=i;bj=j;bk=k;}
       }
     }
   }
   if(bi<0) break;
   a[bi]=-a[bi];a[bj]=-a[bj];a[bk]=-a[bk]; E+=bestd; compute_C();
   if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(a));save_best();}
 }
 printf("FINAL E=%lld F=%.4f time=%.2f rounds=%d\n",bestE,31684.0/(2.0*bestE),(double)(clock()-tstart)/CLOCKS_PER_SEC,rounds);
 return 0;
}
