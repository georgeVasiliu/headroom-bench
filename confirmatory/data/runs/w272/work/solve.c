#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 47
static int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static int ori[8][7][2],nori;
static int *pl;      /* placements: cell ids, 7 per placement */
static int *plx,*ply;
static int npl;
static int occ[N*N];
static int cur[2000],ncur;
static int best[2000],nbest;
static double tlimit;
static clock_t t0;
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
  /* cell -> placement lists */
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
static int *ord;
static int cand[20000],ncand;
static unsigned char inCand[20000];
static void greedyall(){
  for(int i=0;i<npl;i++){int j=i+rnd()%(npl-i);int t=ord[i];ord[i]=ord[j];ord[j]=t;}
  for(int i=0;i<npl;i++)tryadd(ord[i]);
}
int main(int argc,char**argv){
  tlimit=argc>1?atof(argv[1]):20.0;
  t0=clock();
  gen();buildpl();
  ord=malloc(sizeof(int)*npl);
  for(int i=0;i<npl;i++)ord[i]=i;
  memset(occ,0,sizeof occ);
  int curbest=0;
  while(now()<tlimit){
    if(ncur==0){
      greedyall();
      if(ncur>curbest){curbest=ncur;nbest=ncur;memcpy(best,cur,sizeof(int)*ncur);savebest();}
      continue;
    }
    int savecur[2000];int nsave=ncur;memcpy(savecur,cur,sizeof(int)*ncur);
    int s=3+rnd()%10;
    int wx=rnd()%N, wy=rnd()%N;
    int x0=wx-s/2,y0=wy-s/2,x1=x0+s,y1=y0+s;
    if(x0<0)x0=0; if(y0<0)y0=0; if(x1>N)x1=N; if(y1>N)y1=N;
    /* collect candidates and remove pieces intersecting window */
    ncand=0;
    int keep[2000];int nkeep=0;
    for(int y=y0;y<y1;y++)for(int x=x0;x<x1;x++){
      int c=x*N+y;
      for(int t=cplStart[c];t<cplStart[c+1];t++){int p=cplList[t];if(!inCand[p]){inCand[p]=1;cand[ncand++]=p;}}
    }
    /* mark which pieces hit window: use piece of first cell */
    int hit[2000];
    for(int i=0;i<ncur;i++){
      int p=cur[i];int h=0;
      for(int j=0;j<7;j++){int x=plx[7*p+j],y=ply[7*p+j];if(x>=x0&&x<x1&&y>=y0&&y<y1){h=1;break;}}
      hit[i]=h;
      if(!h)keep[nkeep++]=p;
    }
    for(int i=0;i<ncur;i++)if(hit[i])delpiece(cur[i]);
    ncur=nkeep;memcpy(cur,keep,sizeof(int)*nkeep);
    for(int i=0;i<ncand;i++){int j=i+rnd()%(ncand-i);int t=cand[i];cand[i]=cand[j];cand[j]=t;}
    for(int i=0;i<ncand;i++){tryadd(cand[i]);inCand[cand[i]]=0;}
    if(ncur>curbest){
      curbest=ncur;nbest=ncur;memcpy(best,cur,sizeof(int)*ncur);savebest();
      fprintf(stderr,"t=%.2f best=%d\n",now(),curbest);
    } else if(ncur<nsave){
      for(int i=0;i<ncur;i++)delpiece(cur[i]);
      ncur=0;
      for(int i=0;i<nsave;i++){int p=savecur[i];const int*q=pl+7*p;for(int j=0;j<7;j++)occ[q[j]]=1;cur[ncur++]=p;}
      if((rnd()%128)==0){for(int i=0;i<ncur;i++)delpiece(cur[i]);ncur=0;}
    }
  }
  fprintf(stderr,"final best=%d\n",nbest);
  savebest();
  return 0;
}
