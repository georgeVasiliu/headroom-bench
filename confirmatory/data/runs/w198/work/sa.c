#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define MAXN 32
int n,L[MAXN][MAXN],cv[MAXN][MAXN],score,bestscore;
unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int ri(int m){ return (int)(rnd()%(unsigned)m); }
static inline double rdd(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }
int pairc(int a,int b){ int sig[MAXN]; for(int c=0;c<n;c++) sig[L[a][c]]=L[b][c];
  int cnt=0; for(int x=0;x<n;x++){int y=sig[x]; if(y!=x&&sig[y]==x) cnt++;} return cnt>>1; }
void fullcv(void){ score=0; for(int i=0;i<n;i++) for(int j=i+1;j<n;j++){int v=pairc(i,j); cv[i][j]=v; score+=v;} }
void transpose(void){ for(int i=0;i<n;i++) for(int j=i+1;j<n;j++){int t=L[i][j];L[i][j]=L[j][i];L[j][i]=t;} fullcv(); }
void save(const char*fn){ FILE*f=fopen(fn,"w"); for(int i=0;i<n;i++){for(int j=0;j<n;j++) fprintf(f,j?" %d":"%d",L[i][j]); fprintf(f,"\n");} fclose(f); }
int main(int argc,char**argv){
  n=atoi(argv[1]); const char*in=argv[2]; const char*out=argv[3];
  rs=strtoull(argv[4],0,10); double secs=atof(argv[5]); double T0=atof(argv[6]),T1=atof(argv[7]);
  FILE*f=fopen(in,"r"); for(int i=0;i<n;i++) for(int j=0;j<n;j++) if(fscanf(f,"%d",&L[i][j])!=1) return 1; fclose(f);
  fullcv(); bestscore=score; save(out);
  clock_t st=clock(); long long it=0;
  while(1){ if((it&255)==0){ double el=(double)(clock()-st)/CLOCKS_PER_SEC; if(el>secs) break; } it++;
    double el=(double)(clock()-st)/CLOCKS_PER_SEC; double T=T0*pow(T1/T0,el/secs);
    int r1=ri(n),r2=ri(n); if(r1==r2) continue;
    int sig[MAXN],cid[MAXN],vis[MAXN];
    for(int c=0;c<n;c++) sig[L[r1][c]]=L[r2][c];
    int ncy=0; memset(vis,0,sizeof(int)*n);
    for(int x=0;x<n;x++) if(!vis[x]){int y=x; while(!vis[y]){vis[y]=1;cid[y]=ncy;y=sig[y];} ncy++;}
    int inc[MAXN],any=0;
    for(int k=0;k<ncy;k++){inc[k]=(rdd()<0.5);any|=inc[k];}
    if(!any) inc[ri(ncy)]=1;
    int mc[MAXN],nm=0;
    for(int c=0;c<n;c++) if(inc[cid[L[r1][c]]]) mc[nm++]=c;
    int old=cv[r1<r2?r1:r2][r1<r2?r2:r1];
    for(int r=0;r<n;r++) if(r!=r1&&r!=r2) old+=cv[r<r1?r:r1][r<r1?r1:r]+cv[r<r2?r:r2][r<r2?r2:r];
    for(int i=0;i<nm;i++){int c=mc[i];int t=L[r1][c];L[r1][c]=L[r2][c];L[r2][c]=t;}
    int nw=pairc(r1,r2);
    for(int r=0;r<n;r++) if(r!=r1&&r!=r2) nw+=pairc(r1,r)+pairc(r2,r);
    int delta=nw-old;
    if(delta>=0||rdd()<exp(delta/T)){
      score+=delta;
      cv[r1<r2?r1:r2][r1<r2?r2:r1]=pairc(r1,r2);
      for(int r=0;r<n;r++) if(r!=r1&&r!=r2){ cv[r<r1?r:r1][r<r1?r1:r]=pairc(r1,r); cv[r<r2?r:r2][r<r2?r2:r]=pairc(r2,r); }
      if(score>bestscore){bestscore=score; save(out);}
    } else { for(int i=0;i<nm;i++){int c=mc[i];int t=L[r1][c];L[r1][c]=L[r2][c];L[r2][c]=t;} }
    if((it%3000)==0) transpose();
  }
  printf("best %d\n",bestscore); return 0;
}
