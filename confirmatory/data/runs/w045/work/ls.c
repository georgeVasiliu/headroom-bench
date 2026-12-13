#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
static int n;
static int L[20][20], pos[20][20], P[20][20];
static long long T;
static unsigned long long rs;
static unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static double rndd(){ return (double)(rnd()>>11)*(1.0/9007199254740992.0);}
static int paircount(int a,int b){int cnt=0;for(int c=0;c<n;c++){int p=pos[b][L[a][c]];if(p!=c&&L[a][p]==L[b][c])cnt++;}return cnt/2;}
static void rebuild(void){
  for(int r=0;r<n;r++)for(int s=0;s<n;s++)pos[r][L[r][s]]=s;
  T=0;for(int a=0;a<n;a++)for(int b=a+1;b<n;b++){P[a][b]=P[b][a]=paircount(a,b);T+=P[a][b];}
}
static void readfile(const char*f){
  FILE*fp=fopen(f,"r");if(!fp){fprintf(stderr,"no file\n");exit(1);}int v;int cnt=0;
  while(fscanf(fp,"%d",&v)==1){L[cnt/n][cnt%n]=v;cnt++;}
  fclose(fp); if(cnt!=n*n){fprintf(stderr,"bad file %d\n",cnt);exit(1);} rebuild();
}
static void dihedral(int m){ /* order 2m dihedral */
  n=2*m;
  for(int a=0;a<2*m;a++)for(int b=0;b<2*m;b++){
    int ai=a%m, ae=a/m, bi=b%m, be=b/m, ci, ce;
    if(ae==0){ci=(ai+bi)%m;ce=be;}
    else{ci=(ai-bi+m*4)%m;ce=1-be;}
    L[a][b]=ci*2+ce;
  }
  rebuild();
}
static void printsq(FILE*fp){for(int r=0;r<n;r++){for(int c=0;c<n;c++)fprintf(fp,c?" %d":"%d",L[r][c]);fprintf(fp,"\n");}}
int main(int argc,char**argv){
  /* args: n mode(0=file,1=dihedral,2=random) file timeLimit seed out */
  n=atoi(argv[1]); int mode=atoi(argv[2]); const char*out=argv[6];
  double tlim=atof(argv[4]); rs=strtoull(argv[5],0,10)|1ULL;
  if(mode==0) readfile(argv[3]);
  else if(mode==1){ dihedral(n/2); }
  else { for(int r=0;r<n;r++)for(int c=0;c<n;c++)L[r][c]=(r+c)%n; /*cyclic*/ 
         for(int k=0;k<1000;k++){ /* random latin via random row/col/sym perms */ }
         rebuild(); }
  long long bestT=T; int bestL[20][20]; memcpy(bestL,L,sizeof(L));
  clock_t start=clock();
  double temp=1.2;
  long long iters=0, since=0;
  
  while(1){
    if((iters&1023)==0){ if((double)(clock()-start)/CLOCKS_PER_SEC>tlim) break; }
    iters++;
    int mv=rnd()%100;
    if(mv<2){ /* column move: swap segments of two columns along cycles */
      int c1=rnd()%n,c2=rnd()%n; if(c1==c2)continue;
      /* rho[r] = row r' with L[r'][c1]==L[r][c2] */
      static int cpos[20][20]; for(int r=0;r<n;r++)for(int s=0;s<n;s++)cpos[r][s]=s;
      /* need column position: colpos[c][sym]=row */
      int rho[20]; for(int r=0;r<n;r++){int s=L[r][c2]; int rr; for(rr=0;rr<n;rr++) if(L[rr][c1]==s) break; rho[r]=rr;}
      int vis[20]={0},ncyc=0,cycstart[20],cyclen[20];
      for(int r=0;r<n;r++) if(!vis[r]){int x=r;cycstart[ncyc]=r;int len=0;while(!vis[x]){vis[x]=1;x=rho[x];len++;}ncyc++;}
      int in[20]={0}; int any=0;
      for(int i=0;i<ncyc;i++){ if(rndd()<0.5){ /* include this cycle */ int x=cycstart[i]; while(!in[x]){in[x]=1;x=rho[x];} any=1;} }
      if(!any){int i=rnd()%ncyc;int x=cycstart[i];while(!in[x]){in[x]=1;x=rho[x];}}
      int all=1; for(int r=0;r<n;r++) if(!in[r]) all=0;
      if(all){ int i=rnd()%ncyc;int x=cycstart[i];while(in[x]){in[x]=0;x=rho[x];}}
      for(int r=0;r<n;r++) if(in[r]){int t=L[r][c1];L[r][c1]=L[r][c2];L[r][c2]=t;}
      long long oldT=T; rebuild(); long long d=T-oldT;
      if(d>=0||rndd()<exp((double)d/temp)){ if(T>bestT){bestT=T;memcpy(bestL,L,sizeof(L));} }
      else { for(int r=0;r<n;r++) if(in[r]){int t=L[r][c1];L[r][c1]=L[r][c2];L[r][c2]=t;} rebuild(); }
      continue;
    }
    if(mv<4){ /* isotopy diversification */
      int pr[20],pc[20],ps[20];for(int i=0;i<n;i++){pr[i]=i;pc[i]=i;ps[i]=i;}
      for(int i=n-1;i>0;i--){int j=rnd()%(i+1);int t=pr[i];pr[i]=pr[j];pr[j]=t;t=pc[i];pc[i]=pc[j];pc[j]=t;t=ps[i];ps[i]=ps[j];ps[j]=t;}
      int M[20][20];for(int r=0;r<n;r++)for(int c=0;c<n;c++)M[r][c]=ps[L[pr[r]][pc[c]]];
      memcpy(L,M,sizeof(M)); rebuild();
      if(T>bestT){bestT=T;memcpy(bestL,L,sizeof(L));}
      continue;
    }
    /* row move */
    int r1=rnd()%n,r2=rnd()%n; if(r1==r2)continue;
    int pi[20]; for(int c=0;c<n;c++) pi[c]=pos[r2][L[r1][c]];
    int vis[20]={0},ncyc=0,cs[20],cl[20];
    for(int c=0;c<n;c++) if(!vis[c]){int x=c;cs[ncyc]=c;int len=0;while(!vis[x]){vis[x]=1;x=pi[x];len++;}ncyc++;}
    int in[20]={0},any=0;
    for(int i=0;i<ncyc;i++) if(rndd()<0.5){int x=cs[i];while(!in[x]){in[x]=1;x=pi[x];}any=1;}
    if(!any){int i=rnd()%ncyc;int x=cs[i];while(!in[x]){in[x]=1;x=pi[x];}}
    int all=1;for(int c=0;c<n;c++) if(!in[c]) all=0;
    if(all){int i=rnd()%ncyc;int x=cs[i];while(in[x]){in[x]=0;x=pi[x];}}
    long long old=0;
    for(int x=0;x<n;x++) if(x!=r1&&x!=r2) old+=P[r1][x]+P[r2][x];
    old+=P[r1][r2];
    for(int c=0;c<n;c++) if(in[c]){int t=L[r1][c];L[r1][c]=L[r2][c];L[r2][c]=t;}
    for(int c=0;c<n;c++){pos[r1][L[r1][c]]=c;pos[r2][L[r2][c]]=c;}
    long long nw=0;
    for(int x=0;x<n;x++) if(x!=r1&&x!=r2){int p1=paircount(r1,x),p2=paircount(r2,x);P[r1][x]=P[x][r1]=p1;P[r2][x]=P[x][r2]=p2;nw+=p1+p2;}
    int p12=paircount(r1,r2);P[r1][r2]=P[r2][r1]=p12;nw+=p12;
    long long d=nw-old;
    if(d>=0||rndd()<exp((double)d/temp)){ T+=d; if(T>bestT){bestT=T;memcpy(bestL,L,sizeof(L));since=0;} }
    else { for(int c=0;c<n;c++) if(in[c]){int t=L[r1][c];L[r1][c]=L[r2][c];L[r2][c]=t;}
           for(int c=0;c<n;c++){pos[r1][L[r1][c]]=c;pos[r2][L[r2][c]]=c;}
           for(int x=0;x<n;x++) if(x!=r1&&x!=r2){int p1=paircount(r1,x),p2=paircount(r2,x);P[r1][x]=P[x][r1]=p1;P[r2][x]=P[x][r2]=p2;}
           int q=paircount(r1,r2);P[r1][r2]=P[r2][r1]=q; }
    since++;
    if(since>200000){ /* reheat: restore best, raise temp */ memcpy(L,bestL,sizeof(L)); rebuild(); temp=temp*1.5>2.0?2.0:temp*1.5; since=0; }
    if((iters&8191)==0){ temp*=0.9995; if(temp<0.15) temp=0.15; }
  }
  FILE*fp=fopen(out,"w");memcpy(L,bestL,sizeof(L));printsq(fp);fclose(fp);
  printf("n=%d best=%lld iters=%lld\n",n,bestT,iters);
  return 0;
}
