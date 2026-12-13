#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 178
#define R 32
static int a[R][N],C[R][N],E[R];
static unsigned long long rs;
static inline unsigned long long xrand(){unsigned long long x=rs;x^=x<<13;x^=x>>7;x^=x<<17;rs=x;return x;}
static inline int rnd(int n){return (int)(xrand()%(unsigned)n);}
static inline double urand(){return (xrand()>>11)*(1.0/9007199254740992.0);}
static double T[R];
static void recompute(int r){E[r]=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[r][i]*a[r][i+k];C[r][k]=c;E[r]+=c*c;}}
static inline int delta(int r,int j){int aj=a[r][j];long long d=0;int*aa=a[r];int*CC=C[r];for(int k=1;k<N;k++){int s=0;if(j+k<N)s+=aa[j+k];if(j-k>=0)s+=aa[j-k];int dc=-2*aj*s;d+=2*(long long)CC[k]*dc+(long long)dc*dc;}return (int)d;}
static inline void flip(int r,int j){int aj=a[r][j];int*aa=a[r];int*CC=C[r];for(int k=1;k<N;k++){int s=0;if(j+k<N)s+=aa[j+k];if(j-k>=0)s+=aa[j-k];int dc=-2*aj*s;E[r]+=2*CC[k]*dc+dc*dc;CC[k]+=dc;}aa[j]=-aj;}
static void savebest(const char*fn,int*a){FILE*f=fopen(fn,"w");for(int i=0;i<N;i++)fputc(a[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
int main(int argc,char**argv){
 double limit=argc>1?atof(argv[1]):10.0; const char*out=argc>2?argv[2]:"ptbest.txt";
 rs=argc>3?strtoull(argv[3],0,10):88172645463325252ULL;
 double Tmin=argc>4?atof(argv[4]):0.4, Tmax=argc>5?atof(argv[5]):40.0;
 for(int r=0;r<R;r++){T[r]=Tmin*pow(Tmax/Tmin,(double)r/(R-1));}
 clock_t start=clock();
 int bestE=1<<30,besta[N];
 for(int r=0;r<R;r++){for(int i=0;i<N;i++)a[r][i]=(rnd(2)?1:-1);a[r][0]=1;recompute(r);}
 int order[N]; for(int i=0;i<N;i++)order[i]=i;
 long long sweeps=0;
 while((double)(clock()-start)/CLOCKS_PER_SEC<limit){
  for(int r=0;r<R;r++){
   for(int i=N-1;i>0;i--){int j=rnd(i+1);int t=order[i];order[i]=order[j];order[j]=t;}
   for(int q=0;q<N;q++){
    int j=order[q];int d=delta(r,j);
    if(d<=0 || urand()<exp(-d/T[r])) flip(r,j);
   }
   if(E[r]<bestE){bestE=E[r];memcpy(besta,a[r],sizeof(besta));savebest(out,besta);fprintf(stderr,"sweep %lld r %d E=%d\n",sweeps,r,bestE);fflush(stderr);}
  }
  // swaps
  for(int r=0;r<R-1;r++){
   if(urand()< exp( (1.0/T[r]-1.0/T[r+1])*(E[r+1]-E[r]) )){
    // swap states
    int tmp[N]; memcpy(tmp,a[r],sizeof(tmp)); memcpy(a[r],a[r+1],sizeof(tmp)); memcpy(a[r+1],tmp,sizeof(tmp));
    memcpy(tmp,C[r],sizeof(tmp)); memcpy(C[r],C[r+1],sizeof(tmp)); memcpy(C[r+1],tmp,sizeof(tmp));
    int te=E[r];E[r]=E[r+1];E[r+1]=te;
   }
  }
  sweeps++;
 }
 fprintf(stderr,"done sweeps=%lld bestE=%d\n",sweeps,bestE);
 memcpy(a[0],besta,sizeof(besta)); savebest(out,besta);printf("%d\n",bestE);return 0;
}
