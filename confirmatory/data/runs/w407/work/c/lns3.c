#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define N 47
#define MAXP 800
static int npo; static int ox[8][7], oy[8][7];
static void norm(int*xs,int*ys){int mx=1<<30,my=1<<30;for(int i=0;i<7;i++){if(xs[i]<mx)mx=xs[i];if(ys[i]<my)my=ys[i];}
 for(int i=0;i<7;i++){xs[i]-=mx;ys[i]-=my;}
 for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(xs[i]>xs[j]||(xs[i]==xs[j]&&ys[i]>ys[j])){int t=xs[i];xs[i]=xs[j];xs[j]=t;t=ys[i];ys[i]=ys[j];ys[j]=t;}}
static void addshape(int*xs,int*ys){int a[7],b[7];for(int i=0;i<7;i++){a[i]=xs[i];b[i]=ys[i];}norm(a,b);
 for(int k=0;k<npo;k++){int s=1;for(int i=0;i<7;i++)if(ox[k][i]!=a[i]||oy[k][i]!=b[i])s=0;if(s)return;}
 for(int i=0;i<7;i++){ox[npo][i]=a[i];oy[npo][i]=b[i];}npo++;}
static void gen(){int x0[7]={0,0,0,0,1,2,2},y0[7]={0,1,2,3,1,0,1};int xs[7],ys[7];
 for(int f=0;f<2;f++)for(int r=0;r<4;r++){for(int i=0;i<7;i++){int x=f?-x0[i]:x0[i],y=y0[i];for(int t=0;t<r;t++){int nx=y,ny=-x;x=nx;y=ny;}xs[i]=x;ys[i]=y;}addshape(xs,ys);}}

typedef struct{int r[7];uint64_t m[7];}PL;
static PL pcs[MAXP]; static int npc=0,nactive=0; static int freelist[MAXP]; static int nfree=0;
static uint64_t occ[N]; static int cp[N*N];
static void delpiece(int id){for(int i=0;i<7;i++){occ[pcs[id].r[i]]&=~pcs[id].m[i];cp[pcs[id].r[i]*N+__builtin_ctzll(pcs[id].m[i])]=-1;}pcs[id].r[0]=-1;freelist[nfree++]=id;nactive--;}
static void addpiecePL(PL p){int id;if(nfree)id=freelist[--nfree];else id=npc++;nactive++;pcs[id]=p;
 for(int i=0;i<7;i++){occ[p.r[i]]|=p.m[i];cp[p.r[i]*N+__builtin_ctzll(p.m[i])]=id;}}
static uint64_t rs=88172645463325252ULL;
static inline uint64_t rnd(){uint64_t x=rs;x^=x<<13;x^=x>>7;x^=x<<17;rs=x;return x;}

static int WW,HH,BX,BY;
static PL lp[12000]; static int nlp;
static int lstart[1200],lcnt[1200]; static int llist[1200*300];
static uint64_t avail[48];
static int target,bestfound,found; static int cursol[120],sol[120]; static int curcnt2;
static long long nodes,nodelim;

static int dfs(int start){
  nodes++;
  if(nodes>nodelim) return 0;
  int tot=WW*HH;
  int idx=-1;
  for(int i=start;i<tot;i++){ if((avail[i/WW]>>(i%WW))&1){idx=i;break;} }
  if(idx<0){ if(curcnt2>=target){bestfound=curcnt2;memcpy(sol,cursol,sizeof(int)*curcnt2);found=1;return 1;} return 0;}
  int fr=0;
  for(int r=idx/WW;r<HH;r++){ uint64_t v=avail[r]; if(r==idx/WW) v&=~((1ULL<<(idx%WW))-1); fr+=__builtin_popcountll(v); }
  if(curcnt2+fr/7<target) return 0;
  int st=lstart[idx],en=st+lcnt[idx];
  for(int k=st;k<en;k++){
    int p=llist[k]; int ok=1;
    for(int i=0;i<7;i++) if((avail[lp[p].r[i]]&lp[p].m[i])!=lp[p].m[i]){ok=0;break;}
    if(!ok)continue;
    for(int i=0;i<7;i++) avail[lp[p].r[i]]&=~lp[p].m[i];
    cursol[curcnt2++]=p;
    if(dfs(idx+1)) return 1;
    curcnt2--;
    for(int i=0;i<7;i++) avail[lp[p].r[i]]|=lp[p].m[i];
    if(nodes>nodelim) return 0;
  }
  avail[idx/WW]&=~(1ULL<<(idx%WW));
  if(dfs(idx+1)) return 1;
  avail[idx/WW]|=1ULL<<(idx%WW);
  return 0;
}

static int solvewin(int bw,int bh,uint64_t*fm,int tgt,long long nl,int*outp){
  WW=bw;HH=bh;
  int tot=bw*bh;
  for(int i=0;i<tot;i++) lcnt[i]=0;
  nlp=0;
  for(int o=0;o<npo;o++){
    int mw=0,mh=0;for(int i=0;i<7;i++){if(ox[o][i]>mw)mw=ox[o][i];if(oy[o][i]>mh)mh=oy[o][i];}
    if(mw>=bw||mh>=bh)continue;
    for(int dx=0;dx+mw<bw;dx++)for(int dy=0;dy+mh<bh;dy++){
      int mn=1<<30;
      for(int i=0;i<7;i++){int id=(oy[o][i]+dy)*bw+ox[o][i]+dx;if(id<mn)mn=id;}
      lcnt[mn]++;nlp++;
    }
  }
  int s=0;for(int i=0;i<tot;i++){lstart[i]=s;s+=lcnt[i];}
  static int fill[1200]; memset(fill,0,sizeof(int)*tot);
  nlp=0;
  for(int o=0;o<npo;o++){
    int mw=0,mh=0;for(int i=0;i<7;i++){if(ox[o][i]>mw)mw=ox[o][i];if(oy[o][i]>mh)mh=oy[o][i];}
    if(mw>=bw||mh>=bh)continue;
    for(int dx=0;dx+mw<bw;dx++)for(int dy=0;dy+mh<bh;dy++){
      int mn=1<<30;PL*p=&lp[nlp];
      for(int i=0;i<7;i++){int xx=ox[o][i]+dx,yy=oy[o][i]+dy;p->r[i]=yy;p->m[i]=1ULL<<xx;int id=yy*bw+xx;if(id<mn)mn=id;}
      llist[lstart[mn]+fill[mn]++]=nlp;nlp++;
    }
  }
  memcpy(avail,fm,sizeof(uint64_t)*bh);
  curcnt2=0;nodes=0;nodelim=nl;target=tgt;found=0;bestfound=0;
  dfs(0);
  if(found){for(int i=0;i<bestfound;i++)outp[i]=sol[i];return bestfound;}
  return -1;
}

int main(int argc,char**argv){
  setvbuf(stderr,NULL,_IONBF,0);
  gen();
  double timelim=argc>1?atof(argv[1]):30.0;
  rs=argc>2?strtoull(argv[2],0,10):12345;
  long long nodelim=argc>3?atoll(argv[3]):20000;
  FILE*f=fopen("/work/best.txt","r");
  npc=0;nactive=0;nfree=0;memset(occ,0,sizeof(occ));for(int i=0;i<N*N;i++)cp[i]=-1;
  if(f){int t[14];while(1){int got=0;for(int k=0;k<14;k++){if(fscanf(f,"%d",&t[k])!=1){got=1;break;}}if(got)break;
    PL p;for(int k=0;k<7;k++){p.r[k]=t[2*k+1];p.m[k]=1ULL<<t[2*k];}addpiecePL(p);}fclose(f);}
  fprintf(stderr,"init %d\n",nactive);
  struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);double t0=ts.tv_sec+1e-9*ts.tv_nsec;
  int iters=0,best=nactive;int out[120];
  uint64_t fm[48];int rem[600];PL saved[600];
  while(1){
    struct timespec t2;clock_gettime(CLOCK_MONOTONIC,&t2);
    double el=t2.tv_sec+1e-9*t2.tv_nsec-t0;
    if(el>timelim)break;
    iters++;
    int w=11+rnd()%12,h=11+rnd()%12;
    int x0,y0;
    if((rnd()%10)<8){
      int fe=0;
      for(int t=0;t<30;t++){int c=rnd()%(N*N);int r=c/N,cc=c%N;if(!((occ[r]>>cc)&1)){x0=cc-w/2;y0=r-h/2;fe=1;break;}}
      if(!fe){x0=rnd()%(N-w+1);y0=rnd()%(N-h+1);}
    } else {x0=rnd()%(N-w+1);y0=rnd()%(N-h+1);}
    if(x0<0)x0=0;if(y0<0)y0=0;if(x0+w>N)x0=N-w;if(y0+h>N)y0=N-h;
    int nrem=0;
    for(int yy=y0;yy<y0+h;yy++)for(int xx=x0;xx<x0+w;xx++){
      int id=cp[yy*N+xx];
      if(id>=0){int dup=0;for(int k=0;k<nrem;k++)if(rem[k]==id){dup=1;break;}if(!dup)rem[nrem++]=id;}
    }
    /* freed region = window cells + removed pieces cells; compute bbox */
    int minx=x0,maxx=x0+w-1,miny=y0,maxy=y0+h-1;
    for(int k=0;k<nrem;k++){saved[k]=pcs[rem[k]];
      for(int i=0;i<7;i++){int xx=__builtin_ctzll(saved[k].m[i]),yy=saved[k].r[i];
        if(xx<minx)minx=xx;if(xx>maxx)maxx=xx;if(yy<miny)miny=yy;if(yy>maxy)maxy=yy;}}
    int bw=maxx-minx+1,bh=maxy-miny+1;
    if(bw>44||bh>44){continue;}
    memset(fm,0,sizeof(uint64_t)*bh);
    for(int yy=y0;yy<y0+h;yy++)for(int xx=x0;xx<x0+w;xx++) fm[yy-miny]|=1ULL<<(xx-minx);
    for(int k=0;k<nrem;k++)for(int i=0;i<7;i++){int xx=__builtin_ctzll(saved[k].m[i]),yy=saved[k].r[i];fm[yy-miny]|=1ULL<<(xx-minx);}
    for(int k=0;k<nrem;k++) delpiece(rem[k]);
    int tgt=nrem+1; if((rnd()%10)<2) tgt=nrem;
    int r=solvewin(bw,bh,fm,tgt,nodelim,out);
    if(r>=nrem && !(r==nrem && (rnd()&3))){
      for(int i=0;i<r;i++){PL p=lp[out[i]];for(int k=0;k<7;k++){p.r[k]+=miny;p.m[k]<<=minx;}addpiecePL(p);}
      if(nactive>best){best=nactive;
        FILE*g=fopen("/work/solution.txt","w");
        for(int i=0;i<npc;i++){if(pcs[i].r[0]<0)continue;for(int k=0;k<7;k++)fprintf(g,"%d %d ",__builtin_ctzll(pcs[i].m[k]),pcs[i].r[k]);fprintf(g,"\n");}
        fclose(g);
        fprintf(stderr,"it %d t %.2f pieces %d\n",iters,el,nactive);}
    } else { for(int k=0;k<nrem;k++) addpiecePL(saved[k]); }
  }
  fprintf(stderr,"done iters=%d pieces=%d\n",iters,nactive);
  return 0;
}
