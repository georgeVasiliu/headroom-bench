#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>
#define MX 20
int n; int L[MX][MX], pos[MX][MX], pi[MX][MX][MX], tt[MX][MX];
int bestsc=-1, bestL[MX][MX];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int ri(int m){return (int)(rnd()%(unsigned long long)m);}
static inline double rd(){return (rnd()>>11)*(1.0/9007199254740992.0);}
void save(const char*p){FILE*f=fopen(p,"w");for(int i=0;i<n;i++){for(int c=0;c<n;c++)fprintf(f,c?" %d":"%d",L[i][c]);fprintf(f,"\n");}fclose(f);}
void load(const char*p){FILE*f=fopen(p,"r");if(!f){printf("nofile\n");exit(1);}for(int i=0;i<n;i++)for(int c=0;c<n;c++)if(fscanf(f,"%d",&L[i][c])!=1)exit(1);fclose(f);}
void rebuild(){
  for(int i=0;i<n;i++)for(int s=0;s<n;s++)pos[i][s]=-1;
  for(int i=0;i<n;i++)for(int c=0;c<n;c++)pos[i][L[i][c]]=c;
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
    for(int c=0;c<n;c++)pi[i][j][c]=pos[j][L[i][c]];
    int k=0;for(int c=0;c<n;c++){int c2=pi[i][j][c];if(c2!=c&&pi[i][j][c2]==c)k++;}
    tt[i][j]=k/2;}
}
int score(){int s=0;for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)s+=tt[i][j];return s;}
void upd(int i,int j){if(i>j){int z=i;i=j;j=z;}
  for(int c=0;c<n;c++)pi[i][j][c]=pos[j][L[i][c]];
  int k=0;for(int c=0;c<n;c++){int c2=pi[i][j][c];if(c2!=c&&pi[i][j][c2]==c)k++;}
  tt[i][j]=k/2;}
int main(int argc,char**argv){
  n=atoi(argv[1]); const char*st=argc>2?argv[2]:0; const char*out=argc>3?argv[3]:"b.txt";
  long iters=argc>4?atol(argv[4]):1000000;
  double T0=argc>5?atof(argv[5]):1.5, T1=argc>6?atof(argv[6]):0.02;
  rs^=(unsigned long long)time(0)*1000003ULL;
  if(st)load(st); else for(int i=0;i<n;i++)for(int c=0;c<n;c++)L[i][c]=(i+c)%n;
  rebuild(); int cur=score(); bestsc=cur; memcpy(bestL,L,sizeof L); save(out);
  int or_[MX*MX][2], orl; int inR[MX],inC[MX];
  for(long it=0;it<iters;it++){
    double T=T0*pow(T1/T0,(double)it/(double)iters);
    int r=ri(n),c=ri(n); int s=L[r][c]; int t=ri(n-1); if(t>=s)t++;
    /* build orbit */
    orl=0; int cr=r,cc=c; int guard=0;
    or_[orl][0]=cr; or_[orl][1]=cc; orl++;
    for(;;){
      int j1=pos[cr][t]; or_[orl][0]=cr; or_[orl][1]=j1; orl++;
      int i1; for(i1=0;i1<n;i1++)if(L[i1][j1]==s)break;
      if(i1==r&&j1==c)break;
      or_[orl][0]=i1; or_[orl][1]=j1; orl++;
      cr=i1;cc=j1;
      if(++guard>60)break;
    }
    if(guard>60)continue;
    /* apply swap */
    for(int z=0;z<orl;z++){int a=or_[z][0],b=or_[z][1];int v=L[a][b];L[a][b]=(v==s?t:s);}
    for(int z=0;z<orl;z++){int a=or_[z][0],b=or_[z][1];pos[a][L[a][b]]=b;}
    for(int i=0;i<n;i++)inR[i]=0;
    for(int z=0;z<orl;z++)inR[or_[z][0]]=1;
    int oldsum=0,newsum=0;
    for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)if(inR[i]||inR[j])oldsum+=tt[i][j];
    for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)if(inR[i]||inR[j])upd(i,j);
    for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)if(inR[i]||inR[j])newsum+=tt[i][j];
    int d=newsum-oldsum;
    if(d>=0||rd()<exp(d/T)){
      cur+=d;
      if(cur>bestsc){bestsc=cur;memcpy(bestL,L,sizeof L);save(out);printf("it %ld best %d\n",it,bestsc);fflush(stdout);}
    } else {
      for(int z=0;z<orl;z++){int a=or_[z][0],b=or_[z][1];int v=L[a][b];L[a][b]=(v==s?t:s);}
      for(int z=0;z<orl;z++){int a=or_[z][0],b=or_[z][1];pos[a][L[a][b]]=b;}
      for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)if(inR[i]||inR[j])upd(i,j);
    }
  }
  printf("final %d\n",bestsc); return 0;
}
