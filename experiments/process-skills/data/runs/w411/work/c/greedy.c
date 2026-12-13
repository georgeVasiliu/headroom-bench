#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
static int W=47,H=47;
static int px[7]={0,0,0,0,1,2,2}, py[7]={0,1,2,3,1,0,1};
typedef struct{int r[7];uint64_t b[7];int x0,y0,x1,y1;} Pl;
static Pl*pls;static int npls,cappls;
static int *cstart,*clist;
static uint64_t av[64];
static struct timespec T0;
static double el(){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return (t.tv_sec-T0.tv_sec)+1e-9*(t.tv_nsec-T0.tv_nsec);}
static uint64_t rs=88172645463325252ULL;
static inline uint64_t rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static void addpl(int cx[7],int cy[7]){
  if(npls==cappls){cappls=cappls?cappls*2:1024;pls=realloc(pls,sizeof(Pl)*cappls);}
  Pl*p=&pls[npls];int idx[7];
  for(int i=0;i<7;i++)idx[i]=cy[i]*W+cx[i];
  for(int i=1;i<7;i++){int v=idx[i],x=cx[i],y=cy[i],j=i-1;while(j>=0&&idx[j]>v){idx[j+1]=idx[j];cx[j+1]=cx[j];cy[j+1]=cy[j];j--;}idx[j+1]=v;cx[j+1]=x;cy[j+1]=y;}
  int x0=99,y0=99,x1=-1,y1=-1;
  for(int i=0;i<7;i++){p->r[i]=cy[i];p->b[i]=1ULL<<cx[i];if(cx[i]<x0)x0=cx[i];if(cx[i]>x1)x1=cx[i];if(cy[i]<y0)y0=cy[i];if(cy[i]>y1)y1=cy[i];}
  p->x0=x0;p->y0=y0;p->x1=x1;p->y1=y1;
  npls++;
}
static void genpls(){
  int shapes[8][7][2];int ns=0;
  int cur[7][2];for(int i=0;i<7;i++){cur[i][0]=px[i];cur[i][1]=py[i];}
  for(int t=0;t<4;t++){
    for(int rf=0;rf<2;rf++){
      int s[7][2];
      for(int i=0;i<7;i++){s[i][0]=cur[i][0];s[i][1]=rf?-cur[i][1]:cur[i][1];}
      int mnx=99,mny=99;
      for(int i=0;i<7;i++){if(s[i][0]<mnx)mnx=s[i][0];if(s[i][1]<mny)mny=s[i][1];}
      for(int i=0;i<7;i++){s[i][0]-=mnx;s[i][1]-=mny;}
      int ok=1;
      for(int q=0;q<ns;q++){int same=1;for(int i=0;i<7;i++){int f=0;for(int j=0;j<7;j++)if(shapes[q][j][0]==s[i][0]&&shapes[q][j][1]==s[i][1]){f=1;break;}if(!f){same=0;break;}}if(same){ok=0;break;}}
      if(ok){for(int i=0;i<7;i++){shapes[ns][i][0]=s[i][0];shapes[ns][i][1]=s[i][1];}ns++;}
    }
    int nc[7][2];for(int i=0;i<7;i++){nc[i][0]=cur[i][1];nc[i][1]=-cur[i][0];}
    memcpy(cur,nc,sizeof(cur));
  }
  npls=0;
  for(int s=0;s<ns;s++){
    int mx=0,my=0;for(int i=0;i<7;i++){if(shapes[s][i][0]>mx)mx=shapes[s][i][0];if(shapes[s][i][1]>my)my=shapes[s][i][1];}
    for(int dy=0;dy+my<H;dy++)for(int dx=0;dx+mx<W;dx++){
      int cx[7],cy[7];for(int i=0;i<7;i++){cx[i]=shapes[s][i][0]+dx;cy[i]=shapes[s][i][1]+dy;}
      addpl(cx,cy);
    }
  }
  cstart=calloc(W*H+1,sizeof(int));clist=malloc(sizeof(int)*npls*7);
  for(int p=0;p<npls;p++)for(int i=0;i<7;i++)cstart[pls[p].r[i]*W+__builtin_ctzll(pls[p].b[i])+1]++;
  for(int i=0;i<W*H;i++)cstart[i+1]+=cstart[i];
  int*fill=calloc(W*H,sizeof(int));
  for(int p=0;p<npls;p++)for(int i=0;i<7;i++){int c=pls[p].r[i]*W+__builtin_ctzll(pls[p].b[i]);clist[cstart[c]+fill[c]++]=p;}
  free(fill);
  fprintf(stderr,"npls=%d\n",npls);
}
/* current solution: list of placement ids */
static int solp[400];static int nsolp=0;
static int best[400];static int nbest=0;
/* fill rect greedily; allowed placements fully inside rect and empty */
static int fillrect(int x0,int y0,int x1,int y1,int mode){
  int cnt=0;
  for(int y=y0;y<=y1;y++){
    for(int x=x0;x<=x1;x++){
      uint64_t bit=1ULL<<x;
      if(av[y]&bit)continue;
      int c=y*W+x;
      int cand[64],nc=0;
      for(int k=cstart[c];k<cstart[c+1]&&nc<64;k++){
        Pl*P=&pls[clist[k]];
        if(P->x0<x0||P->x1>x1||P->y0<y0||P->y1>y1)continue;
        int ok=1;
        for(int i=0;i<7;i++)if(av[P->r[i]]&P->b[i]){ok=0;break;}
        if(ok)cand[nc++]=clist[k];
      }
      if(nc==0){continue;} /* hole */
      int pick;
      if(mode==0)pick=cand[rnd()%nc];
      else{
        /* choose best by local score: minimize isolated empty cells */
        int bs=-1,bv=1<<30;
        int lim=nc<8?nc:8;
        for(int t=0;t<lim;t++){
          int pi=cand[(t+(int)(rnd()%nc))%nc];Pl*P=&pls[pi];
          for(int i=0;i<7;i++)av[P->r[i]]|=P->b[i];
          int score=0;
          /* count empty cells in neighborhood with no valid placement */
          for(int yy=P->y0-1;yy<=P->y1+1;yy++){ if(yy<y0||yy>y1)continue;
            for(int xx=P->x0-1;xx<=P->x1+1;xx++){ if(xx<x0||xx>x1)continue;
              if(av[yy]&(1ULL<<xx))continue;
              int cc=yy*W+xx,has=0;
              for(int k2=cstart[cc];k2<cstart[cc+1];k2++){
                Pl*Q=&pls[clist[k2]];
                if(Q->x0<x0||Q->x1>x1||Q->y0<y0||Q->y1>y1)continue;
                int ok2=1;for(int i=0;i<7;i++)if(av[Q->r[i]]&Q->b[i]){ok2=0;break;}
                if(ok2){has=1;break;}
              }
              if(!has)score++;
            }
          }
          for(int i=0;i<7;i++)av[P->r[i]]&=~P->b[i];
          if(score<bv){bv=score;bs=pi;}
        }
        pick=bs<0?cand[rnd()%nc]:bs;
      }
      Pl*P=&pls[pick];
      for(int i=0;i<7;i++)av[P->r[i]]|=P->b[i];
      if(nsolp<400)solp[nsolp++]=pick;
      cnt++;
    }
  }
  return cnt;
}
static int countpieces(){int c=0;for(int y=0;y<H;y++)c+=__builtin_popcountll(av[y]);return (W*H-c)/7;}
static void save(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=0;i<nbest;i++){Pl*P=&pls[best[i]];for(int j=0;j<7;j++)fprintf(f,"%d %d%s",__builtin_ctzll(P->b[j]),P->r[j],j==6?"\n":" ");}
  fclose(f);
}

int main(int argc,char**argv){
  double tlim=atof(argv[1]);int mode=atoi(argv[2]);
  if(argc>3)rs=rs*1000003ULL+atoi(argv[3])*2654435761ULL;
  clock_gettime(CLOCK_MONOTONIC,&T0);
  genpls();
  memset(av,0,sizeof(av));
  nsolp=0;
  fillrect(0,0,W-1,H-1,mode);
  int cur=nsolp;
  memcpy(best,solp,sizeof(int)*nsolp);nbest=nsolp;
  fprintf(stderr,"init %d\n",cur);
  save("best.txt");
  long long it=0;
  int removedlist[400];
  while(el()<tlim){
    it++;
    int s=4+(int)(rnd()%13);
    int x0=(int)(rnd()%(W-s+1)), y0=(int)(rnd()%(H-s+1));
    int x1=x0+s-1,y1=y0+s-1;
    int kept=0,nrem=0;
    for(int i=0;i<nsolp;i++){
      Pl*P=&pls[solp[i]];
      if(P->x1<x0||P->x0>x1||P->y1<y0||P->y0>y1){solp[kept++]=solp[i];}
      else{nrem++;removedlist[nrem-1]=solp[i];for(int j=0;j<7;j++)av[P->r[j]]&=~P->b[j];}
    }
    nsolp=kept;
    int added=fillrect(x0,y0,x1,y1,mode);
    if(nsolp>=cur || (rnd()%1000<5 && nsolp>=cur-3)){
      cur=nsolp;
      if(nsolp>nbest){memcpy(best,solp,sizeof(int)*nsolp);nbest=nsolp;save("best.txt");fprintf(stderr,"it=%lld best=%d t=%.1f\n",it,nbest,el());}
    } else {
      for(int i=0;i<added;i++){Pl*P=&pls[solp[nsolp-1-i]];for(int j=0;j<7;j++)av[P->r[j]]&=~P->b[j];}
      nsolp=kept;
      for(int i=0;i<nrem;i++){Pl*P=&pls[removedlist[i]];for(int j=0;j<7;j++)av[P->r[j]]|=P->b[j];solp[nsolp++]=removedlist[i];}
    }
  }
  fprintf(stderr,"done best=%d it=%lld\n",nbest,it);
  save("best.txt");
  return 0;
}
