#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 23
#define P 529
#define MAXT 40000
int tri[MAXT][3]; int nt=0;
int *tlist[P]; int tcnt[P];
int tidx[P][400];
int inS[P]; int cnt[MAXT]; int viol=0; int sz=0;
int best[P]; int bestsz=0;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rndd(){return (rnd()>>11)*(1.0/9007199254740992.0);}
int main(int argc,char**argv){
  int seed = argc>1?atoi(argv[1]):1; rs = 88172645463325252ULL ^ (seed*1000003ULL);
  // enumerate triples
  for(int x=0;x<N;x++)for(int y=0;y<N;y++){
    for(int dx=-N;dx<=N;dx++)for(int dy=-N;dy<=N;dy++){
      if(!dx&&!dy)continue;
      int cx=x+3*dx, cy=y+3*dy;
      if(cx<0||cx>=N||cy<0||cy>=N)continue;
      int a=x*N+y, b=(x+dx)*N+(y+dy), c=cx*N+cy;
      // dedupe by requiring a<b<c? not sorted; use sorted and dedupe via set
      int t[3]={a,b,c};
      for(int i=0;i<3;i++)for(int j=i+1;j<3;j++)if(t[j]<t[i]){int tmp=t[i];t[i]=t[j];t[j]=tmp;}
      // check duplicate
      int dup=0;
      for(int i=0;i<nt;i++) if(tri[i][0]==t[0]&&tri[i][1]==t[1]&&tri[i][2]==t[2]){dup=1;break;}
      if(dup)continue;
      if(nt>=MAXT){printf("overflow\n");return 1;}
      tri[nt][0]=t[0];tri[nt][1]=t[1];tri[nt][2]=t[2];
      for(int i=0;i<3;i++) tidx[t[i]][tcnt[t[i]]++]=nt;
      nt++;
    }
  }
  printf("nt=%d\n",nt);
  // SA
  double W = 8.0;
  int bestviol=1<<30;
  for(int iter=0;iter<2000000;iter++){
    if(iter%500000==0){
      // reinit random with prob ~0.5
      for(int i=0;i<P;i++){inS[i]= rndd()<0.5; }
      for(int i=0;i<nt;i++)cnt[i]=0;
      for(int i=0;i<nt;i++)cnt[i]=inS[tri[i][0]]+inS[tri[i][1]]+inS[tri[i][2]];
      viol=0;sz=0;
      for(int i=0;i<nt;i++)if(cnt[i]==3)viol++;
      for(int i=0;i<P;i++)sz+=inS[i];
    }
    double T = 1.0*(1.0 - (iter%500000)/500000.0)*0.9+0.05;
    int p = rnd()%P;
    int d1=0,d2=0;
    if(inS[p]){
      // remove: delta f = -1 + W*(#triples with cnt==3)
      for(int k=0;k<tcnt[p];k++){int t=tidx[p][k]; if(cnt[t]==3)d2++; }
      double df = -1.0 + W*d2;
      if(df<0 || rndd()<exp(-df/T)){
        inS[p]=0; sz--;
        for(int k=0;k<tcnt[p];k++){int t=tidx[p][k]; if(cnt[t]==3)viol--; cnt[t]--;}
      }
    } else {
      for(int k=0;k<tcnt[p];k++){int t=tidx[p][k]; if(cnt[t]==2)d1++; }
      double df = 1.0 - W*d1;
      if(df<0 || rndd()<exp(-df/T)){
        inS[p]=1; sz++;
        for(int k=0;k<tcnt[p];k++){int t=tidx[p][k]; cnt[t]++; if(cnt[t]==3)viol++;}
      }
    }
    if(viol==0 && sz>bestsz){bestsz=sz; memcpy(best,inS,sizeof(inS));
      FILE*f=fopen("best.txt","w"); for(int i=0;i<P;i++)if(best[i])fprintf(f,"%d %d\n",i/N,i%N); fclose(f);
    }
  }
  printf("bestsz=%d\n",bestsz);
  return 0;
}
