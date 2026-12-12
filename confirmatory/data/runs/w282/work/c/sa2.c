#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 20
static int L[N][N],pos[N][N],posc[N][N],cnt[N][N];
static long long total,bestscore=-1;
static int best[N][N];
static int saveL[N][N],saveC[N][N]; static long long saveT;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rnd(int n){return (int)(xr()%(unsigned)n);}
static int paircnt(int a,int b){int c=0;int*p1=pos[a];int*L2=L[b];
  for(int s=0;s<N;s++){int t=L2[p1[s]];if(t!=s&&L2[p1[t]]==s)c++;}return c>>1;}
static void fullcount(){total=0;for(int i=0;i<N;i++)for(int j=0;j<N;j++)cnt[i][j]=0;
  for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){int v=paircnt(i,j);cnt[i][j]=v;total+=v;}}
static void rebuildpos(){for(int r=0;r<N;r++)for(int c=0;c<N;c++){pos[r][L[r][c]]=c;posc[c][L[r][c]]=r;}}
static int changed[N],nch;
static void upd(){for(int i=0;i<nch;i++){int r=changed[i];
  for(int j=0;j<N;j++){if(j==r)continue;int a=r<j?r:j,b=r<j?j:r;int v=paircnt(a,b);total+=v-cnt[a][b];cnt[a][b]=v;}}}
static int cycbuf[N];
// returns cycle length; fills changed[]
static int doMove(int dir){
  int a=rnd(N),b=rnd(N); if(a==b)b=(b+1)%N;
  int perm[N]; int cl=0;
  if(dir==0){int*p1=pos[a];int*Lb=L[b];for(int s=0;s<N;s++)perm[s]=Lb[p1[s]];
    // random cycle
    int st=rnd(N),x=st; do{cycbuf[cl++]=x;x=perm[x];}while(x!=st);
    for(int i=0;i<cl;i++){int sy=cycbuf[i];int c=pos[a][sy];L[a][c]=perm[sy];L[b][c]=sy;}
    changed[0]=a;changed[1]=b;nch=2;
  } else if(dir==1){
    for(int x=0;x<N;x++){int r=posc[a][x];perm[x]=L[r][b];}
    int st=rnd(N),x=st; do{cycbuf[cl++]=x;x=perm[x];}while(x!=st);
    nch=0; for(int i=0;i<cl;i++){int sy=cycbuf[i];int r=posc[a][sy];L[r][a]=perm[sy];L[r][b]=sy;changed[nch++]=r;}
  } else {
    int st=rnd(N),x=st; do{cycbuf[cl++]=x;x=posc[pos[x][a]][b];}while(x!=st);
    nch=0; for(int i=0;i<cl;i++){int r=cycbuf[i];int c1=pos[r][a],c2=pos[r][b];L[r][c1]=b;L[r][c2]=a;changed[nch++]=r;}
  }
  rebuildpos(); upd(); return cl;
}
static void readfile(const char*fn){FILE*f=fopen(fn,"r");if(!f){printf("nofile\n");exit(1);}
  for(int i=0;i<N;i++)for(int j=0;j<N;j++)if(fscanf(f,"%d",&L[i][j])!=1){printf("bad\n");exit(1);}fclose(f);}
int main(int argc,char**argv){
  rs^=(unsigned long long)time(NULL)*2654435761ULL ^ (unsigned long long)(argc>5?atoll(argv[5]):0)*97;
  if(argc>1&&strcmp(argv[1],"-")!=0)readfile(argv[1]); else for(int i=0;i<N;i++)for(int j=0;j<N;j++)L[i][j]=(i+j)%N;
  rebuildpos();fullcount();bestscore=total;memcpy(best,L,sizeof L);
  printf("start %lld\n",total);
  long long iters=argc>2?atoll(argv[2]):5000000LL;
  double T0=argc>3?atof(argv[3]):1.0,T1=argc>4?atof(argv[4]):0.05,T=T0;
  for(long long it=0;it<iters;it++){
    if((it&511)==0)T=T0*pow(T1/T0,(double)it/(double)iters);
    memcpy(saveL,L,sizeof L);memcpy(saveC,cnt,sizeof cnt);saveT=total;
    doMove(rnd(3));
    double d=(double)(total-saveT);
    if(d>=0||(xr()%1000000ULL)<(unsigned long long)(1000000.0*exp(d/T))){
      if(total>bestscore){bestscore=total;memcpy(best,L,sizeof L);
        FILE*f=fopen("/work/best.txt","w");for(int i=0;i<N;i++){for(int j=0;j<N;j++)fprintf(f,"%d ",L[i][j]);fprintf(f,"\n");}fclose(f);
        printf("best %lld it %lld\n",bestscore,it);fflush(stdout);}
    } else {memcpy(L,saveL,sizeof L);memcpy(cnt,saveC,sizeof cnt);total=saveT;rebuildpos();}
  }
  printf("final %lld\n",bestscore);return 0;}
