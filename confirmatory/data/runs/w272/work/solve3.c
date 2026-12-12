#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 47
static int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static int ori[8][7][2],nori;
static int *pl,*plx,*ply,npl;
static int occ[N*N];
static int cur[2000],ncur;
static int best[2000],nbest;
static double tlimit; static clock_t t0;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static double now(){return (double)(clock()-t0)/CLOCKS_PER_SEC;}
static void gen(){
  int seen[8][7][2];int ns=0;
  for(int r=0;r<4;r++)for(int m=0;m<2;m++){
    int t[7][2];
    for(int i=0;i<7;i++){int x=base[i][0],y=base[i][1];if(m)x=-x;for(int k=0;k<r;k++){int nx=y,ny=-x;x=nx;y=ny;}t[i][0]=x;t[i][1]=y;}
    int mx=99,my=99;for(int i=0;i<7;i++){if(t[i][0]<mx)mx=t[i][0];if(t[i][1]<my)my=t[i][1];}
    for(int i=0;i<7;i++){t[i][0]-=mx;t[i][1]-=my;}
    for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(t[j][0]<t[i][0]||(t[j][0]==t[i][0]&&t[j][1]<t[i][1])){int a=t[i][0],b=t[i][1];t[i][0]=t[j][0];t[i][1]=t[j][1];t[j][0]=a;t[j][1]=b;}
    int dup=0;for(int k=0;k<ns;k++){int eq=1;for(int i=0;i<7;i++)if(seen[k][i][0]!=t[i][0]||seen[k][i][1]!=t[i][1]){eq=0;break;}if(eq){dup=1;break;}}
    if(!dup){for(int i=0;i<7;i++){seen[ns][i][0]=t[i][0];seen[ns][i][1]=t[i][1];}ns++;}
  }
  nori=ns;for(int k=0;k<ns;k++)for(int i=0;i<7;i++){ori[k][i][0]=seen[k][i][0];ori[k][i][1]=seen[k][i][1];}
}
static int *cplStart,*cplList;
static void buildpl(){
  int maxp=8*N*N;
  pl=malloc(sizeof(int)*7*maxp);plx=malloc(sizeof(int)*7*maxp);ply=malloc(sizeof(int)*7*maxp);
  npl=0;
  for(int k=0;k<nori;k++){
    int w=0,h=0;for(int i=0;i<7;i++){if(ori[k][i][0]+1>w)w=ori[k][i][0]+1;if(ori[k][i][1]+1>h)h=ori[k][i][1]+1;}
    for(int dx=0;dx+w<=N;dx++)for(int dy=0;dy+h<=N;dy++){
      for(int i=0;i<7;i++){int x=ori[k][i][0]+dx,y=ori[k][i][1]+dy;pl[7*npl+i]=x*N+y;plx[7*npl+i]=x;ply[7*npl+i]=y;}
      npl++;
    }
  }
  int *cnt=calloc(N*N,sizeof(int));
  for(int p=0;p<npl;p++)for(int i=0;i<7;i++)cnt[pl[7*p+i]]++;
  cplStart=malloc(sizeof(int)*(N*N+1));
  int s=0;for(int c=0;c<N*N;c++){cplStart[c]=s;s+=cnt[c];}cplStart[N*N]=s;
  cplList=malloc(sizeof(int)*s);
  int *pos=malloc(sizeof(int)*N*N);memcpy(pos,cplStart,sizeof(int)*N*N);
  for(int p=0;p<npl;p++)for(int i=0;i<7;i++)cplList[pos[pl[7*p+i]]++]=p;
  free(pos);free(cnt);
  fprintf(stderr,"placements %d\n",npl);
}
static void savebest(){
  FILE*f=fopen("/work/best.txt","w");
  for(int i=0;i<nbest;i++){int p=best[i];for(int j=0;j<7;j++)fprintf(f,"%s%d %d",j?" ":"",plx[7*p+j],ply[7*p+j]);fprintf(f,"\n");}
  fclose(f);
}
static inline int tryadd(int p){
  const int*q=pl+7*p;
  for(int i=0;i<7;i++)if(occ[q[i]])return 0;
  for(int i=0;i<7;i++)occ[q[i]]=1;
  cur[ncur++]=p;return 1;
}
static inline void delpiece(int p){const int*q=pl+7*p;for(int i=0;i<7;i++)occ[q[i]]=0;}
static int *tmpc;
static int xs[N],ys[N];
/* compactness-scored greedy fill of window; dir = scan direction bits */
static void fill(int x0,int y0,int x1,int y1,int dir){
  int xa=x0,xb=x1,ya=y0,yb=y1;
  int dxs=1,dys=1;
  if(dir&1){xa=x1-1;xb=x0-1;dxs=-1;}
  if(dir&2){ya=y1-1;yb=y0-1;dys=-1;}
  for(int y=ya;y!=yb;y+=dys)for(int x=xa;x!=xb;x+=dxs){
    int c=x*N+y;
    if(occ[c])continue;
    int n=0;
    for(int t=cplStart[c];t<cplStart[c+1];t++){
      int p=cplList[t];const int*q=pl+7*p;int ok=1;
      for(int i=0;i<7;i++)if(occ[q[i]]){ok=0;break;}
      if(ok)tmpc[n++]=p;
    }
    if(!n)continue;
    int bs=-1,bn=0,bp=0;
    for(int i=0;i<n;i++){
      int p=tmpc[i];const int*q=pl+7*p;int sc=0;
      for(int j=0;j<7;j++){int cc=q[j];int cx=cc/N,cy=cc%N;
        if(cx>0&&occ[cc-N])sc++; if(cx<N-1&&occ[cc+N])sc++;
        if(cy>0&&occ[cc-1])sc++; if(cy<N-1&&occ[cc+1])sc++;}
      if(sc>bs){bs=sc;bn=1;bp=p;} else if(sc==bs){bn++;if(rnd()%(unsigned)bn==0)bp=p;}
    }
    tryadd(bp);
  }
}
int main(int argc,char**argv){
  tlimit=argc>1?atof(argv[1]):20.0;
  t0=clock();gen();buildpl();
  tmpc=malloc(sizeof(int)*4*npl);
  memset(occ,0,sizeof occ);
  int curbest=0; long iters=0;
  /* multi-start: random full fills */
  double phase1=tlimit*0.25;
  while(now()<phase1){
    memset(occ,0,sizeof occ);ncur=0;
    fill(0,0,N,N,(int)(rnd()%4));
    if(ncur>curbest){curbest=ncur;nbest=ncur;memcpy(best,cur,sizeof(int)*ncur);savebest();
      fprintf(stderr,"t=%.2f fullfill best=%d\n",now(),curbest);}
  }
  /* R&R from best */
  memset(occ,0,sizeof occ);ncur=0;
  for(int i=0;i<nbest;i++){int p=best[i];const int*q=pl+7*p;for(int j=0;j<7;j++)occ[q[j]]=1;cur[ncur++]=p;}
  int savecur[2000];
  while(now()<tlimit){
    iters++;
    int nsave=ncur;memcpy(savecur,cur,sizeof(int)*ncur);
    int s=4+rnd()%10;
    int wx,wy,tries=0;
    do{ wx=rnd()%N;wy=rnd()%N;tries++; }while(occ[wx*N+wy] && tries<30);
    int x0=wx-s/2,y0=wy-s/2,x1=x0+s,y1=y0+s;
    if(x0<0)x0=0;if(y0<0)y0=0;if(x1>N)x1=N;if(y1>N)y1=N;
    int keep[2000];int nkeep=0;
    for(int i=0;i<ncur;i++){
      int p=cur[i];int h=0;
      for(int j=0;j<7;j++){int x=plx[7*p+j],y=ply[7*p+j];if(x>=x0&&x<x1&&y>=y0&&y<y1){h=1;break;}}
      if(h)delpiece(p);else keep[nkeep++]=p;
    }
    ncur=nkeep;memcpy(cur,keep,sizeof(int)*nkeep);
    fill(x0,y0,x1,y1,(int)(rnd()%4));
    if(ncur>=nsave){
      if(ncur>curbest){curbest=ncur;nbest=ncur;memcpy(best,cur,sizeof(int)*ncur);savebest();
        fprintf(stderr,"t=%.2f best=%d it=%ld\n",now(),curbest,iters);}
    } else {
      for(int i=0;i<ncur;i++)delpiece(cur[i]);
      ncur=0;
      for(int i=0;i<nsave;i++){int p=savecur[i];const int*q=pl+7*p;for(int j=0;j<7;j++)occ[q[j]]=1;cur[ncur++]=p;}
    }
  }
  fprintf(stderr,"final best=%d iters=%ld\n",nbest,iters);
  savebest();
  return 0;
}
