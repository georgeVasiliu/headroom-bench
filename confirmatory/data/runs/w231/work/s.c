#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#define MAXN 64
int n;
int L[MAXN][MAXN], pos[MAXN][MAXN], posc[MAXN][MAXN], tv[MAXN][MAXN];
long long total;
unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int ri(int m){ return (int)(rnd()%(unsigned long long)m); }
static inline double rd(){ return (double)(rnd()>>11)/9007199254740992.0; }
int pairt(int i,int j){int cnt=0;for(int c=0;c<n;c++){int c2=pos[j][L[i][c]];if(pos[j][L[i][c2]]==c)cnt++;}return cnt>>1;}
void full_rebuild(){for(int r=0;r<n;r++)for(int s=0;s<n;s++){pos[r][L[r][s]]=s;posc[s][L[r][s]]=r;}total=0;for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){int t=pairt(i,j);tv[i][j]=tv[j][i]=t;total+=t;}}
int vis[MAXN],cycStart[MAXN],ncyc,cycCols[MAXN],cycLen;
void row_move(int i,int j){
  for(int c=0;c<n;c++)vis[c]=0;ncyc=0;
  for(int c=0;c<n;c++)if(!vis[c]){int len=0,x=c;while(!vis[x]){vis[x]=1;x=pos[j][L[i][x]];len++;}if(len>=2)cycStart[ncyc++]=c;}
  if(!ncyc){cycLen=0;return;}
  int st=cycStart[ri(ncyc)];cycLen=0;int x=st;
  do{cycCols[cycLen++]=x;x=pos[j][L[i][x]];}while(x!=st);
}
void apply_row_swap(int i,int j){
  for(int t=0;t<cycLen;t++){int x=cycCols[t];int s1=L[i][x],s2=L[j][x];
    L[i][x]=s2;L[j][x]=s1;pos[i][s2]=x;pos[j][s1]=x;posc[x][s1]=j;posc[x][s2]=i;}
}
void col_move(int c1,int c2){
  for(int r=0;r<n;r++)vis[r]=0;ncyc=0;
  for(int r=0;r<n;r++)if(!vis[r]){int len=0,x=r;while(!vis[x]){vis[x]=1;x=posc[L[x][c1]][c2];len++;}if(len>=2)cycStart[ncyc++]=r;}
  if(!ncyc){cycLen=0;return;}
  int st=cycStart[ri(ncyc)];cycLen=0;int x=st;
  do{cycCols[cycLen++]=x;x=posc[L[x][c1]][c2];}while(x!=st);
}
void apply_col_swap(int c1,int c2){
  for(int t=0;t<cycLen;t++){int r=cycCols[t];int s1=L[r][c1],s2=L[r][c2];
    L[r][c1]=s2;L[r][c2]=s1;posc[c1][s2]=r;posc[c2][s1]=r;pos[r][s1]=c2;pos[r][s2]=c1;}
}
long long recompute_tv(int i,int j){
  long long d=0;
  for(int k=0;k<n;k++)if(k!=i){int t=pairt(i,k);d+=t-tv[i][k];tv[i][k]=tv[k][i]=t;}
  for(int k=0;k<n;k++)if(k!=j){int t=pairt(j,k);d+=t-tv[j][k];tv[j][k]=tv[k][j]=t;}
  return d;
}
long long recompute_tv1(int i){
  long long d=0;
  for(int k=0;k<n;k++)if(k!=i){int t=pairt(i,k);d+=t-tv[i][k];tv[i][k]=tv[k][i]=t;}
  return d;
}
int best[MAXN][MAXN];long long bestS=-1;
void save(const char*fn){FILE*f=fopen(fn,"w");for(int r=0;r<n;r++){for(int c=0;c<n;c++){if(c)fputc(' ',f);fprintf(f,"%d",L[r][c]);}fputc('\n',f);}fclose(f);}
int main(int argc,char**argv){
  n=atoi(argv[1]);rs=strtoull(argv[2],0,10);long long iters=atoll(argv[3]);
  double T0=atof(argv[4]),T1=atof(argv[5]);int mode=atoi(argv[6]);const char*out=argv[7];
  if(mode==0){for(int r=0;r<n;r++)for(int c=0;c<n;c++)L[r][c]=(r+c)%n;}
  else if(mode==1){int m=n/2;for(int r=0;r<n;r++)for(int c=0;c<n;c++){int a=r>>1,b=r&1,cc=c>>1,d=c&1;
      int s=(b?( (cc*(m-1))%m ):cc);s=(a+s)%m;int dd=b^d;L[r][c]=s*2+dd;}}
  else {FILE*f=fopen(argv[8],"r");for(int r=0;r<n;r++)for(int c=0;c<n;c++)if(fscanf(f,"%d",&L[r][c])!=1){fprintf(stderr,"err\n");exit(1);}fclose(f);}
  full_rebuild();
  for(int r=0;r<n;r++)for(int c=0;c<n;c++)best[r][c]=L[r][c];
  bestS=total;
  long long lastimp=0;
  for(long long it=0;it<iters;it++){
    double T=T0*pow(T1/T0,(double)(it%1000000)/1000000.0);
    int mv=ri(2);int a,b;long long d;
    if(mv==0){a=ri(n);b=ri(n);if(a==b)continue;row_move(a,b);if(!cycLen)continue;apply_row_swap(a,b);d=recompute_tv(a,b);
      if(!(d>=0||rd()<exp((double)d/T))){apply_row_swap(a,b);recompute_tv(a,b);continue;}}
    else{a=ri(n);b=ri(n);if(a==b)continue;col_move(a,b);if(!cycLen)continue;apply_col_swap(a,b);
      /* recompute all pairs involving changed rows */
      int rows[MAXN],nr=0;for(int t=0;t<cycLen;t++)rows[nr++]=cycCols[t];
      d=0;for(int t=0;t<nr;t++)d+=recompute_tv1(rows[t]);
      if(!(d>=0||rd()<exp((double)d/T))){apply_col_swap(a,b);for(int t=0;t<nr;t++)recompute_tv1(rows[t]);continue;}}
    total+=d;
    if(total>bestS){bestS=total;for(int r=0;r<n;r++)for(int c=0;c<n;c++)best[r][c]=L[r][c];save(out);
      for(int r=0;r<n;r++)for(int c=0;c<n;c++)L[r][c]=best[r][c];full_rebuild();lastimp=it;
      fprintf(stderr,"%lld at %lld\n",bestS,it);}
  }
  printf("%lld\n",bestS);
  return 0;
}
