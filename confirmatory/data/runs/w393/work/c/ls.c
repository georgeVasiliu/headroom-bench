#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define W 47
#define H 47
#define NC (W*H)
#define MAXP 40000
static int P0[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static int sh[8][7][2]; static int ns;
static int pc[MAXP][7]; static int np;
static int bx0[MAXP],bx1[MAXP],by0[MAXP],by1[MAXP];
static unsigned int rngs=1;
static inline unsigned int rnd(){rngs^=rngs<<13;rngs^=rngs>>17;rngs^=rngs<<5;return rngs;}
static int occ[NC];
static int placed[340],nplaced;
static int bestsol[340][7],nbest;
static void setup(){
  int cur[7][2];for(int i=0;i<7;i++){cur[i][0]=P0[i][0];cur[i][1]=P0[i][1];}
  ns=0;
  for(int t=0;t<4;t++){
    int nx[7][2];for(int i=0;i<7;i++){nx[i][0]=cur[i][1];nx[i][1]=-cur[i][0];}
    memcpy(cur,nx,sizeof(cur));
    for(int refl=0;refl<2;refl++){
      int mnx=100,mny=100;int tmp[7][2];
      for(int i=0;i<7;i++){tmp[i][0]=refl?-cur[i][0]:cur[i][0];tmp[i][1]=cur[i][1];if(tmp[i][0]<mnx)mnx=tmp[i][0];if(tmp[i][1]<mny)mny=tmp[i][1];}
      for(int i=0;i<7;i++){tmp[i][0]-=mnx;tmp[i][1]-=mny;}
      int dup=0;
      for(int s=0;s<ns;s++){int cnt=0;for(int i=0;i<7;i++)for(int j=0;j<7;j++)if(sh[s][i][0]==tmp[j][0]&&sh[s][i][1]==tmp[j][1])cnt++;if(cnt==7)dup=1;}
      if(!dup){for(int i=0;i<7;i++){sh[ns][i][0]=tmp[i][0];sh[ns][i][1]=tmp[i][1];}ns++;}
    }
  }
  np=0;
  for(int s=0;s<ns;s++){
    int mw=0,mh=0;for(int i=0;i<7;i++){if(sh[s][i][0]>mw)mw=sh[s][i][0];if(sh[s][i][1]>mh)mh=sh[s][i][1];}
    for(int dx=0;dx+mw<W;dx++)for(int dy=0;dy+mh<H;dy++){
      bx0[np]=dx;bx1[np]=dx+mw;by0[np]=dy;by1[np]=dy+mh;
      for(int i=0;i<7;i++)pc[np][i]=(sh[s][i][0]+dx)*H+(sh[s][i][1]+dy);
      np++;
    }
  }
}
/* mini DLX */
#define WN 40000
static int wl[WN],wr[WN],wu[WN],wd[WN],wcc[WN],wsz[WN];
static int wnn,wroot,nactive;
static int wsol[300],wns,cbest,cbestsol[300];
static int wnodecnt,wlimit,timedout;
static int wrowpid[4000]; static int wrowcnt; static int wrownum[WN];
static int wmap[NC]; static int wcolcell[200];
static void wcover(int c){
  wr[wl[c]]=wr[c];wl[wr[c]]=wl[c];nactive--;
  for(int i=wd[c];i!=c;i=wd[i])for(int j=wr[i];j!=i;j=wr[j]){wd[wu[j]]=wd[j];wu[wd[j]]=wu[j];wsz[wcc[j]]--;}
}
static void wuncover(int c){
  for(int i=wu[c];i!=c;i=wu[i])for(int j=wl[i];j!=i;j=wl[j]){wd[wu[j]]=j;wu[wd[j]]=j;wsz[wcc[j]]++;}
  wr[wl[c]]=c;wl[wr[c]]=c;nactive++;
}
static void wrec(){
  if(wns>cbest){cbest=wns;memcpy(cbestsol,wsol,sizeof(int)*wns);}
  if(++wnodecnt>wlimit){timedout=1;return;}
  if(nactive==0)return;
  if(wns+nactive/7<=cbest)return;
  int c=wr[wroot],bc=1<<30;
  for(int j=wr[wroot];j!=wroot;j=wr[j])if(wsz[j]<bc){bc=wsz[j];c=j;if(bc==0)break;}
  if(bc==0){wcover(c);wrec();wuncover(c);return;}
  for(int r=wd[c];r!=c;r=wd[r]){
    wsol[wns++]=r;
    for(int j=wr[r];j!=r;j=wr[j])wcover(wcc[j]);
    wcover(wcc[r]);
    wrec();
    wuncover(wcc[r]);
    for(int j=wl[r];j!=r;j=wl[j])wuncover(wcc[j]);
    wns--;
    if(timedout)return;
  }
  wcover(c);wrec();wuncover(c);
}
static int cand[MAXP];
static int solve_window(int x0,int y0,int x1,int y1,int nodecap,int*out){
  int ncand=0;
  for(int p=0;p<np;p++){
    if(bx1[p]<x0||bx0[p]>x1||by1[p]<y0||by0[p]>y1)continue;
    int ok=1;for(int i=0;i<7;i++)if(occ[pc[p][i]]){ok=0;break;}
    if(ok)cand[ncand++]=p;
  }
  if(ncand==0)return 0;
  for(int c=0;c<NC;c++)wmap[c]=-1;
  int ncol=0;
  for(int t=0;t<ncand;t++){int p=cand[t];for(int i=0;i<7;i++){int c=pc[p][i];if(wmap[c]<0){wmap[c]=ncol;wcolcell[ncol]=c;ncol++;}}}
  if(ncol==0)return 0;
  for(int i=0;i<=ncol;i++){wl[i]=i-1;wr[i]=i+1;wu[i]=i;wd[i]=i;wcc[i]=i;wsz[i]=0;}
  wroot=0;wl[0]=ncol;wr[ncol]=0;wnn=ncol+1;nactive=ncol;
  wrowcnt=0;
  for(int t=0;t<ncand;t++){
    int p=cand[t];int first=wnn;
    for(int i=0;i<7;i++){int c=wmap[pc[p][i]]+1;int x=wnn++;wcc[x]=c;wu[x]=wu[c];wd[x]=c;wd[wu[c]]=x;wu[c]=x;wsz[c]++;wrownum[x]=wrowcnt;}
    for(int i=0;i<7;i++){int x=first+i;wr[x]=(i==6)?first:x+1;wl[x]=(i==0)?first+6:x-1;}
    wrowpid[wrowcnt++]=p;
  }
  wns=0;cbest=0;wnodecnt=0;wlimit=nodecap;timedout=0;
  wrec();
  for(int i=0;i<cbest;i++)out[i]=wrowpid[wrownum[cbestsol[i]]];
  return cbest;
}
static void dump(){
  FILE*f=fopen("best_raw.txt","w");
  for(int i=0;i<nbest;i++){for(int j=0;j<7;j++){int c=bestsol[i][j];fprintf(f,"%d %d ",c/H,c%H);}fprintf(f,"\n");}
  fclose(f);
  printf("best %d\n",nbest);fflush(stdout);
}
int main(int argc,char**argv){
  double tl=argc>1?atof(argv[1]):20.0;
  rngs=(unsigned)(argc>2?atoi(argv[2]):1);
  setup();
  fprintf(stderr,"np=%d\n",np);
  {
    FILE*f=fopen("best274.txt","r");
    nplaced=0;memset(occ,0,sizeof(occ));
    char line[512];
    while(fgets(line,sizeof(line),f)){
      int v[14];int n=0;char*p=line;
      while(n<14){while(*p&&(*p<'0'||*p>'9'))p++;if(!*p)break;int val=0;while(*p>='0'&&*p<='9'){val=val*10+(*p-'0');p++;}v[n++]=val;}
      if(n<14)continue;
      int cells[7];for(int i=0;i<7;i++)cells[i]=v[2*i]*H+v[2*i+1];
      int mnx=100,mny=100;for(int i=0;i<7;i++){int x=cells[i]/H,y=cells[i]%H;if(x<mnx)mnx=x;if(y<mny)mny=y;}
      int pid=-1;
      for(int p2=0;p2<np&&pid<0;p2++){
        if(bx0[p2]!=mnx||by0[p2]!=mny)continue;
        int cnt=0;for(int i=0;i<7;i++)for(int j=0;j<7;j++)if(pc[p2][i]==cells[j])cnt++;
        if(cnt==7)pid=p2;
      }
      if(pid<0){fprintf(stderr,"nomatch\n");continue;}
      for(int j=0;j<7;j++)occ[pc[pid][j]]=1;
      placed[nplaced++]=pid;
    }
    fclose(f);
    nbest=nplaced;for(int i=0;i<nplaced;i++)memcpy(bestsol[i],pc[placed[i]],sizeof(int)*7);
    printf("loaded %d\n",nbest);fflush(stdout);
  }
  clock_t t0=clock();
  long long it=0,acc=0;
  int cur[340][7];int ncur;
  /* reload best */
  ncur=nbest;for(int i=0;i<ncur;i++)memcpy(cur[i],bestsol[i],sizeof(int)*7);
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tl){
    it++;
    memset(occ,0,sizeof(occ));
    for(int i=0;i<ncur;i++)for(int j=0;j<7;j++)occ[cur[i][j]]=1;
    int cx=(int)(rnd()%W),cy=(int)(rnd()%H);
    int rx=2+(int)(rnd()%5),ry=2+(int)(rnd()%5);
    int x0=cx-rx,x1=cx+rx,y0=cy-ry,y1=cy+ry;
    if(x0<0)x0=0;if(y0<0)y0=0;if(x1>W-1)x1=W-1;if(y1>H-1)y1=H-1;
    if((x1-x0+1)*(y1-y0+1)>121){continue;}
    int rem[340],nrem=0,keep[340],nkeep=0;
    for(int i=0;i<ncur;i++){
      int mnx=100,mxx=-1,mny=100,mxy=-1;
      for(int j=0;j<7;j++){int x=cur[i][j]/H,y=cur[i][j]%H;if(x<mnx)mnx=x;if(x>mxx)mxx=x;if(y<mny)mny=y;if(y>mxy)mxy=y;}
      if(mxx>=x0&&mnx<=x1&&mxy>=y0&&mny<=y1){rem[nrem++]=i;}else{keep[nkeep++]=i;}
    }
    for(int i=0;i<nrem;i++)for(int j=0;j<7;j++)occ[cur[rem[i]][j]]=0;
    int out[300];
    int k=solve_window(x0,y0,x1,y1,20000,out);
    if(k>=nrem){
      /* accept */
      ncur=0;
      for(int i=0;i<nkeep;i++)memcpy(cur[ncur++],cur[keep[i]],sizeof(int)*7);
      for(int i=0;i<k;i++)memcpy(cur[ncur++],pc[out[i]],sizeof(int)*7);
      acc++;
      if(ncur>nbest){nbest=ncur;for(int i=0;i<ncur;i++)memcpy(bestsol[i],cur[i],sizeof(int)*7);dump();}
    } else if(k==nrem-1 && (rnd()%8)==0){
      ncur=0;
      for(int i=0;i<nkeep;i++)memcpy(cur[ncur++],cur[keep[i]],sizeof(int)*7);
      for(int i=0;i<k;i++)memcpy(cur[ncur++],pc[out[i]],sizeof(int)*7);
    }
    /* occasionally reset to best */
    if((it&1023)==0 && ncur<nbest-2){ncur=nbest;for(int i=0;i<ncur;i++)memcpy(cur[i],bestsol[i],sizeof(int)*7);}
  }
  fprintf(stderr,"it=%lld acc=%lld\n",it,acc);
  printf("FINAL %d\n",nbest);
  return 0;
}
