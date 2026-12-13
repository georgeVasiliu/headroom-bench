#include <stdio.h>
#include <stdlib.h>
#define N 40
#define W (2*N-1)
static short A2[3*N]; static short C[N]; static short AD[2*N]; static short KX[W]; static int R[N];
static inline int gv(int i){ return (i>=0&&i<N)?A2[N+i]:0; }
int main(){
  srand(7); int i,k,t,u,m;
  for(i=0;i<N;i++) A2[N+i]=(rand()&1)?1:-1;
  for(k=1;k<N;k++){int c=0;for(i=0;i+k<N;i++)c+=A2[N+i]*A2[N+i+k];C[k]=c;}
  for(t=0;t<=2*N-2;t++){int s=0;for(u=0;u<N;u++){int v=t-u;if(v>=0&&v<N)s+=A2[N+u]*A2[N+v];}AD[t]=s;}
  KX[N-1]=0; for(m=0;m<N-1;m++){KX[m]=C[N-1-m];KX[2*N-2-m]=C[N-1-m];}
  for(int j=0;j<N;j++){
    const short*w=A2+j+1; int s=0; for(m=0;m<W;m++) s+=(int)KX[m]*w[m];
    int Rbrute=0; for(k=1;k<N;k++) Rbrute+=C[k]*(gv(j+k)+gv(j-k));
    int G=N-3+2*AD[2*j];
    int Gb=0; for(k=1;k<N;k++){int v=gv(j+k)+gv(j-k);Gb+=v*v;}
    int aj=A2[N+j];
    int db=0; for(k=1;k<N;k++){int v=gv(j+k)+gv(j-k);int dc=-2*aj*v;db+=2*C[k]*dc+dc*dc;}
    if(s!=Rbrute||G!=Gb||(-4*aj*s+4*G)!=db){printf("j=%d R %d/%d G %d/%d dE %d/%d\n",j,s,Rbrute,G,Gb,-4*aj*s+4*G,db);}
  }
  printf("done\n"); return 0;
}
