#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
static int n;
static int L[20][20], pos[20][20], P[20][20];
static long long T, bestT;
static int bestL[20][20];
static unsigned long long rs;
static unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static double rndd(){ return (double)(rnd()>>11)*(1.0/9007199254740992.0);}
static int paircount(int a,int b){int cnt=0;for(int c=0;c<n;c++){int p=pos[b][L[a][c]];if(p!=c&&L[a][p]==L[b][c])cnt++;}return cnt/2;}
static void rebuild(void){
  for(int r=0;r<n;r++)for(int s=0;s<n;s++)pos[r][L[r][s]]=s;
  T=0;for(int a=0;a<n;a++)for(int b=a+1;b<n;b++){P[a][b]=P[b][a]=paircount(a,b);T+=P[a][b];}
}
static void readfile(const char*f){
  FILE*fp=fopen(f,"r");if(!fp){fprintf(stderr,"no file %s\n",f);exit(1);}int v;int cnt=0;
  while(fscanf(fp,"%d",&v)==1){L[cnt/n][cnt%n]=v;cnt++;}
  fclose(fp); if(cnt!=n*n){fprintf(stderr,"bad file %d\n",cnt);exit(1);} rebuild();
}
static void dihedral(int m){ n=2*m;
  for(int a=0;a<2*m;a++)for(int b=0;b<2*m;b++){int ai=a%m,ae=a/m,bi=b%m,be=b/m,ci,ce;
    if(ae==0){ci=(ai+bi)%m;ce=be;}else{ci=(ai-bi+4*m)%m;ce=1-be;}
    L[a][b]=ci*2+ce;} rebuild();}
static void savebest(const char*out){FILE*fp=fopen(out,"w");memcpy(L,bestL,sizeof(L));for(int r=0;r<n;r++){for(int c=0;c<n;c++)fprintf(fp,c?" %d":"%d",L[r][c]);fprintf(fp,"\n");}fclose(fp);}
static int um_r1,um_r2,um_mask; static long long um_d;
static long long applyRow(int r1,int r2,int mask){
  long long old=0;
  for(int x=0;x<n;x++) if(x!=r1&&x!=r2) old+=P[r1][x]+P[r2][x];
  old+=P[r1][r2];
  for(int c=0;c<n;c++) if(mask>>c&1){int t=L[r1][c];L[r1][c]=L[r2][c];L[r2][c]=t;}
  for(int c=0;c<n;c++){pos[r1][L[r1][c]]=c;pos[r2][L[r2][c]]=c;}
  long long nw=0;
  for(int x=0;x<n;x++) if(x!=r1&&x!=r2){int p1=paircount(r1,x),p2=paircount(r2,x);P[r1][x]=P[x][r1]=p1;P[r2][x]=P[x][r2]=p2;nw+=p1+p2;}
  int p12=paircount(r1,r2);P[r1][r2]=P[r2][r1]=p12;nw+=p12;
  long long d=nw-old; T+=d; um_r1=r1;um_r2=r2;um_mask=mask;um_d=d; return d;
}
static void undoRow(void){ int r1=um_r1,r2=um_r2,mask=um_mask;
  for(int c=0;c<n;c++) if(mask>>c&1){int t=L[r1][c];L[r1][c]=L[r2][c];L[r2][c]=t;}
  for(int c=0;c<n;c++){pos[r1][L[r1][c]]=c;pos[r2][L[r2][c]]=c;}
  for(int x=0;x<n;x++) if(x!=r1&&x!=r2){int p1=paircount(r1,x),p2=paircount(r2,x);P[r1][x]=P[x][r1]=p1;P[r2][x]=P[x][r2]=p2;}
  int q=paircount(r1,r2);P[r1][r2]=P[r2][r1]=q; T-=um_d;
}
/* returns mask of cycles subset, or -1 if invalid */
static int randRowMove(int *pr1,int *pr2){
  int r1=rnd()%n,r2=rnd()%n; if(r1==r2) return -1;
  int pi[20]; for(int c=0;c<n;c++) pi[c]=pos[r2][L[r1][c]];
  int vis[20]={0},ncyc=0,cs[20];
  for(int c=0;c<n;c++) if(!vis[c]){int x=c;cs[ncyc++]=c;while(!vis[x]){vis[x]=1;x=pi[x];}}
  if(ncyc<2) return -1;
  int in[20]={0};
  if(rndd()<0.5){ int i=rnd()%ncyc; int x=cs[i]; while(!in[x]){in[x]=1;x=pi[x];} }
  else { int any=0; for(int i=0;i<ncyc;i++) if(rndd()<0.5){int x=cs[i];while(!in[x]){in[x]=1;x=pi[x];}any=1;}
         if(!any){int i=rnd()%ncyc;int x=cs[i];while(!in[x]){in[x]=1;x=pi[x];}}
         int all=1; for(int c=0;c<n;c++) if(!in[c]) all=0;
         if(all){int i=rnd()%ncyc;int x=cs[i];while(in[x]){in[x]=0;x=pi[x];}} }
  int mask=0; for(int c=0;c<n;c++) if(in[c]) mask|=1<<c;
  *pr1=r1;*pr2=r2; return mask;
}
static int randColMove(int *pc1,int *pc2){
  int c1=rnd()%n,c2=rnd()%n; if(c1==c2) return -1;
  int rho[20]; for(int r=0;r<n;r++){int s=L[r][c2];int rr;for(rr=0;rr<n;rr++) if(L[rr][c1]==s) break; rho[r]=rr;}
  int vis[20]={0},ncyc=0,cs[20];
  for(int r=0;r<n;r++) if(!vis[r]){int x=r;cs[ncyc++]=r;while(!vis[x]){vis[x]=1;x=rho[x];}}
  if(ncyc<2) return -1;
  int in[20]={0};
  if(rndd()<0.5){int i=rnd()%ncyc;int x=cs[i];while(!in[x]){in[x]=1;x=rho[x];}}
  else{int any=0;for(int i=0;i<ncyc;i++) if(rndd()<0.5){int x=cs[i];while(!in[x]){in[x]=1;x=rho[x];}any=1;}
       if(!any){int i=rnd()%ncyc;int x=cs[i];while(!in[x]){in[x]=1;x=rho[x];}}
       int all=1;for(int r=0;r<n;r++) if(!in[r]) all=0;
       if(all){int i=rnd()%ncyc;int x=cs[i];while(in[x]){in[x]=0;x=rho[x];}}}
  int mask=0; for(int r=0;r<n;r++) if(in[r]) mask|=1<<r;
  *pc1=c1;*pc2=c2; return mask;
}
int main(int argc,char**argv){
  n=atoi(argv[1]); int mode=atoi(argv[2]); const char*out=argv[5];
  double tlim=atof(argv[3]); rs=strtoull(argv[4],0,10)|1ULL;
  if(mode==0) readfile(argv[6]); else dihedral(n/2);
  bestT=T; memcpy(bestL,L,sizeof(L));
  clock_t start=clock();
  long long iters=0;
  int savedL[20][20], savedpos[20][20], savedP[20][20]; long long savedT;
  long long rounds=0;
  while(1){
    if((iters&255)==0 && (double)(clock()-start)/CLOCKS_PER_SEC>tlim) break;
    /* save state */
    memcpy(savedL,L,sizeof(L)); memcpy(savedpos,pos,sizeof(pos)); memcpy(savedP,P,sizeof(P)); savedT=T;
    /* perturb */
    int k=1+rnd()%12;
    for(int i=0;i<k;i++){
      if(rnd()%100<8){ int c1,c2,m=randColMove(&c1,&c2); if(m<0) continue;
        for(int r=0;r<n;r++) if(m>>r&1){int t=L[r][c1];L[r][c1]=L[r][c2];L[r][c2]=t;} rebuild(); }
      else { int r1,r2,m=randRowMove(&r1,&r2); if(m<0) continue; applyRow(r1,r2,m); }
      iters++;
    }
    /* hill climb */
    int fails=0;
    while(fails<300){
      iters++;
      if((iters&255)==0 && (double)(clock()-start)/CLOCKS_PER_SEC>tlim) break;
      if(rnd()%100<5){ int c1,c2,m=randColMove(&c1,&c2); if(m<0){fails++;continue;}
        long long oldT=T;
        for(int r=0;r<n;r++) if(m>>r&1){int t=L[r][c1];L[r][c1]=L[r][c2];L[r][c2]=t;}
        rebuild(); long long d=T-oldT;
        if(d>0){fails=0;} else if(d==0&&rndd()<0.3){fails++;} else { for(int r=0;r<n;r++) if(m>>r&1){int t=L[r][c1];L[r][c1]=L[r][c2];L[r][c2]=t;} rebuild(); fails++; }
      } else { int r1,r2,m=randRowMove(&r1,&r2); if(m<0){fails++;continue;}
        long long d=applyRow(r1,r2,m);
        if(d>0) fails=0; else if(d==0&&rndd()<0.3) fails++; else {undoRow(); fails++;}
      }
      if(T>bestT){bestT=T;memcpy(bestL,L,sizeof(L));savebest(out);}
    }
    rounds++;
    if(T>bestT){bestT=T;memcpy(bestL,L,sizeof(L));savebest(out);}
    else { memcpy(L,savedL,sizeof(L)); memcpy(pos,savedpos,sizeof(pos)); memcpy(P,savedP,sizeof(P)); T=savedT; }
  }
  savebest(out);
  printf("n=%d best=%lld rounds=%lld iters=%lld\n",n,bestT,rounds,iters);
  return 0;
}
