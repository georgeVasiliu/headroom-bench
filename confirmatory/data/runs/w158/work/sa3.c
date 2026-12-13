#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#ifndef N
#ifndef N
#define N 20
#endif
#endif
int L[N][N], pos[N][N], K[N][N];
int cur;
double rnd(){return rand()/(double)RAND_MAX;}
int kpair(int r1,int r2){
  int sig[N],i,k=0;
  for(i=0;i<N;i++) sig[i]=pos[r2][L[r1][i]];
  for(i=0;i<N;i++) if(sig[sig[i]]==i && i<sig[i]) k++;
  return k;
}
int total(){int t=0,a,b;for(a=0;a<N;a++)for(b=a+1;b<N;b++)t+=kpair(a,b);return t;}
void reindex(){int r,c;for(r=0;r<N;r++)for(c=0;c<N;c++)pos[r][L[r][c]]=c;}
void recomputeK(){int a,b;for(a=0;a<N;a++)for(b=a+1;b<N;b++)K[a][b]=K[b][a]=kpair(a,b);}
int best[N][N]; int bestc=-1;
void savebest(){int r,c;for(r=0;r<N;r++)for(c=0;c<N;c++)best[r][c]=L[r][c];bestc=cur;}
void restore(){int r,c;for(r=0;r<N;r++)for(c=0;c<N;c++)L[r][c]=best[r][c];reindex();recomputeK();cur=bestc;}
void wr(const char*fn){FILE*f=fopen(fn,"w");int r,c;for(r=0;r<N;r++){for(c=0;c<N;c++)fprintf(f,"%d%c",L[r][c],c==N-1?'\n':' ');}fclose(f);}
void wb(const char*fn){FILE*f=fopen(fn,"w");int r,c;for(r=0;r<N;r++){for(c=0;c<N;c++)fprintf(f,"%d%c",best[r][c],c==N-1?'\n':' ');}fclose(f);}
int main(int argc,char**argv){
  int seed=argc>1?atoi(argv[1]):1; srand(seed);
  int mode=argc>2?atoi(argv[2]):0;
  /* build dihedral order 20 */
  int m=N/2, i,j,i2,j2,e1,e2;
  int ei[20],ej[20];
  for(i=0;i<m;i++)for(j=0;j<2;j++){ei[2*i+j]=i;ej[2*i+j]=j;}
  for(e1=0;e1<N;e1++)for(e2=0;e2<N;e2++){
    i=ei[e1];j=ej[e1];i2=ei[e2];j2=ej[e2];
    int i3=((i+(j==0?i2:-i2))%m+m)%m;
    L[e1][e2]=2*i3+(j^j2);
  }
  if(mode==1){ /* random latin square by row shuffles of dihedral columns/symbols */
    int p[20];
    for(i=0;i<N;i++)p[i]=i;
    for(i=N-1;i>0;i--){int q=rand()%(i+1);int t=p[i];p[i]=p[q];p[q]=t;}
    int q2[20];for(i=0;i<N;i++)q2[i]=i;
    for(i=N-1;i>0;i--){int q=rand()%(i+1);int t=q2[i];q2[i]=q2[q];q2[q]=t;}
    int T[20][20];
    for(i=0;i<N;i++)for(j=0;j<N;j++)T[i][j]=q2[L[p[i]][p[j]]];
    for(i=0;i<N;i++)for(j=0;j<N;j++)L[i][j]=T[i][j];
  }
  reindex(); recomputeK(); cur=total(); savebest();
  fprintf(stderr,"start %d\n",cur);
  clock_t t0=clock(); double lim=argc>3?atof(argv[3]):60.0;
  long long moves=0; int noimp=0;
  double T=2.0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<lim){
    if(rnd()<0.02){ /* transpose */
      int T2[N][N];int a,b;for(a=0;a<N;a++)for(b=0;b<N;b++)T2[a][b]=L[b][a];
      for(a=0;a<N;a++)for(b=0;b<N;b++)L[a][b]=T2[a][b];
      reindex();recomputeK();moves++;continue;
    }
    int r1=rand()%N,r2=rand()%N;
    if(r1==r2) continue;
    if(r1>r2){int t=r1;r1=r2;r2=t;}
    int sig[N],c;
    for(c=0;c<N;c++) sig[c]=pos[r2][L[r1][c]];
    if(rnd()<0.75){int c1=rand()%N,c2=rand()%N;if(c1==c2)continue;int oldsum=K[r1][r2],newsum=0,j;for(c=0;c<N;c++)if(c!=r1&&c!=r2)oldsum+=K[r1][c]+K[r2][c];int t=L[r1][c1];L[r1][c1]=L[r1][c2];L[r1][c2]=t;t=L[r2][c1];L[r2][c1]=L[r2][c2];L[r2][c2]=t;pos[r1][L[r1][c1]]=c1;pos[r1][L[r1][c2]]=c2;pos[r2][L[r2][c1]]=c1;pos[r2][L[r2][c2]]=c2;newsum=kpair(r1,r2);for(j=0;j<N;j++)if(j!=r1&&j!=r2)newsum+=kpair(r1,j)+kpair(r2,j);int d=newsum-oldsum,acc=0;if(d>=0)acc=1;else if(T>0.01&&rnd()<exp(d/T))acc=1;if(acc){K[r1][r2]=K[r2][r1]=kpair(r1,r2);for(j=0;j<N;j++)if(j!=r1&&j!=r2){K[r1][j]=K[j][r1]=kpair(r1,j);K[r2][j]=K[j][r2]=kpair(r2,j);}cur+=d;if(cur>bestc){savebest();wb("/work/best.txt");}}else{t=L[r1][c1];L[r1][c1]=L[r1][c2];L[r1][c2]=t;t=L[r2][c1];L[r2][c1]=L[r2][c2];L[r2][c2]=t;pos[r1][L[r1][c1]]=c1;pos[r1][L[r1][c2]]=c2;pos[r2][L[r2][c1]]=c1;pos[r2][L[r2][c2]]=c2;}moves++;T*=0.999995;if(T<0.3)T=1.0;continue;}
    int st=rand()%N, cyc[N],nc=0,x=st;
    do{cyc[nc++]=x;x=sig[x];}while(x!=st && nc<N);
    if(nc<2) continue;
    int oldsum=K[r1][r2],newsum=0;
    for(c=0;c<N;c++) if(c!=r1&&c!=r2) oldsum+=K[r1][c]+K[r2][c];
    for(c=0;c<nc;c++){int cc=cyc[c];int t=L[r1][cc];L[r1][cc]=L[r2][cc];L[r2][cc]=t;pos[r1][L[r1][cc]]=cc;pos[r2][L[r2][cc]]=cc;}
    newsum=kpair(r1,r2);
    int j;
    for(j=0;j<N;j++) if(j!=r1&&j!=r2) newsum+=kpair(r1,j)+kpair(r2,j);
    int d=newsum-oldsum;
    int acc=0;
    if(d>=0) acc=1; else if(T>0.01 && rnd()<exp(d/T)) acc=1;
    if(acc){
      K[r1][r2]=K[r2][r1]=kpair(r1,r2);
      for(j=0;j<N;j++) if(j!=r1&&j!=r2){K[r1][j]=K[j][r1]=kpair(r1,j);K[r2][j]=K[j][r2]=kpair(r2,j);}
      cur+=d;
      if(cur>bestc){savebest();wb("/work/best.txt");}
    } else {
      for(c=0;c<nc;c++){int cc=cyc[c];int t=L[r1][cc];L[r1][cc]=L[r2][cc];L[r2][cc]=t;pos[r1][L[r1][cc]]=cc;pos[r2][L[r2][cc]]=cc;}
    }
    moves++;
    T*=0.999995; if(T<0.15) T=1.5;
  }
  fprintf(stderr,"moves %lld best %d\n",moves,bestc);
  wb("/work/best.txt");
  return 0;
}
