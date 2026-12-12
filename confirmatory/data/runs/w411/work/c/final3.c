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
static struct timespec T0;
static double el(){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return (t.tv_sec-T0.tv_sec)+1e-9*(t.tv_nsec-T0.tv_nsec);}
static uint64_t rs=88172645463325252ULL;
static inline uint64_t rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static int N;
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
static int shapes[8][7][2];static int ns;
static void genpls(){
  ns=0;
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
static unsigned char occ[2209];      /* 0 empty, 1 piece, 2 hole */
static int blocked[20000];
static int cnt[2209];
static int solp[400]; static int nsolp;
static int bestp[400]; static int nbest;
static int inR[2209];
static int rx0,ry0,rx1,ry1;
static void rebuild(){
  for(int p=0;p<npls;p++)blocked[p]=0;
  for(int c=0;c<N;c++)cnt[c]=0;
  for(int p=0;p<npls;p++){Pl*P=&pls[p];int k=0;for(int i=0;i<7;i++)if(occ[P->r[i]*W+__builtin_ctzll(P->b[i])])k++;blocked[p]=k;}
  for(int p=0;p<npls;p++)if(!blocked[p]){Pl*P=&pls[p];for(int i=0;i<7;i++)cnt[P->r[i]*W+__builtin_ctzll(P->b[i])]++;}
}
static inline void setocc(int c,int v){
  if(occ[c]==v)return;
  occ[c]=v;
  int was0 = (v!=0);
  for(int k=cstart[c];k<cstart[c+1];k++){
    int p=clist[k];Pl*P=&pls[p];
    if(was0){ if(blocked[p]==0){ for(int i=0;i<7;i++)cnt[P->r[i]*W+__builtin_ctzll(P->b[i])]--; } blocked[p]++; }
    else { blocked[p]--; if(blocked[p]==0){ for(int i=0;i<7;i++)cnt[P->r[i]*W+__builtin_ctzll(P->b[i])]++; } }
  }
}
static int fillrect(){
  int added=0;
  for(;;){
    int bestc=-1,bestv=1<<30;
    for(int y=ry0;y<=ry1;y++)for(int x=rx0;x<=rx1;x++){
      int c=y*W+x;
      if(occ[c])continue;
      int v=cnt[c];
      if(v<bestv){bestv=v;bestc=c;if(v<=1)goto done;}
    }
    done:
    if(bestc<0)break;
    if(bestv==0){ setocc(bestc,2); continue; }
    /* choose among valid placements covering bestc, inside rect */
    int cand[64],nc=0;
    for(int k=cstart[bestc];k<cstart[bestc+1]&&nc<64;k++){
      int p=clist[k];Pl*P=&pls[p];
      if(blocked[p])continue;
      if(P->x0<rx0||P->x1>rx1||P->y0<ry0||P->y1>ry1)continue;
      cand[nc++]=p;
    }
    if(nc==0){ setocc(bestc,2); continue; }
    int p=cand[rnd()%nc];
    Pl*P=&pls[p];
    for(int i=0;i<7;i++)setocc(P->r[i]*W+__builtin_ctzll(P->b[i]),1);
    solp[nsolp++]=p; added++;
  }
  /* clear hole markers back to empty */
  for(int y=ry0;y<=ry1;y++)for(int x=rx0;x<=rx1;x++){int c=y*W+x;if(occ[c]==2)setocc(c,0);}
  return added;
}
static void save(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=0;i<nbest;i++){Pl*P=&pls[bestp[i]];for(int j=0;j<7;j++)fprintf(f,"%d %d%s",__builtin_ctzll(P->b[j]),P->r[j],j==6?"\n":" ");}
  fclose(f);
}

static int findpl(int cells[7]){
  int mn=cells[0];for(int i=1;i<7;i++)if(cells[i]<mn)mn=cells[i];
  for(int k=cstart[mn];k<cstart[mn+1];k++){
    int p=clist[k];Pl*P=&pls[p];int m=0;
    for(int i=0;i<7;i++){int c=P->r[i]*W+__builtin_ctzll(P->b[i]);
      int f=0;for(int j=0;j<7;j++)if(cells[j]==c){f=1;break;}if(!f){m=1;break;}}
    if(!m)return p;
  }
  return -1;
}
static int TX=0,TY=0;
static const char*OUTF="best.txt";
static int initpattern(const char*fn){
  FILE*f=fopen(fn,"r");int s2,dx,dy,cnt=0;
  while(fscanf(f,"%d %d %d",&s2,&dx,&dy)==3){
    for(int bi=-1;bi<=3;bi++)for(int bj=-1;bj<=3;bj++){
      int ox=dx+14*bi+TX,oy=dy+14*bj+TY;
      int cells[7],ok=1;
      for(int i=0;i<7;i++){int x=shapes[s2][i][0]+ox,y=shapes[s2][i][1]+oy;
        if(x<0||x>=W||y<0||y>=H){ok=0;break;} cells[i]=y*W+x;}
      if(!ok)continue;
      int allfree=1;for(int i=0;i<7;i++)if(occ[cells[i]]){allfree=0;break;}
      if(!allfree)continue;
      int p=findpl(cells);
      if(p<0){fprintf(stderr,"NOPL\n");continue;}
      Pl*P=&pls[p];for(int i=0;i<7;i++)setocc(P->r[i]*W+__builtin_ctzll(P->b[i]),1);
      solp[nsolp++]=p;cnt++;
    }
  }
  fclose(f);
  return cnt;
}
int main(int argc,char**argv){
  double tlim=atof(argv[1]);
  if(argc>4)OUTF=argv[4];
  if(argc>2)rs^=(uint64_t)atoll(argv[2])*2654435761ULL;
  clock_gettime(CLOCK_MONOTONIC,&T0);
  N=W*H;
  genpls();
  int NT=atoi(argv[3]);
  int beststart=0,nbs=0; static int bstate[400];
  for(int trial=0;trial<NT;trial++){
    TX=(int)(rnd()%14); TY=(int)(rnd()%14);
    memset(occ,0,sizeof(occ)); rebuild(); nsolp=0;
    initpattern("pat14.txt");
    rx0=0;ry0=0;rx1=W-1;ry1=H-1;
    fillrect();
    if(nsolp>beststart){beststart=nsolp;nbs=nsolp;memcpy(bstate,solp,sizeof(int)*nsolp);}
  }
  fprintf(stderr,"beststart %d\n",beststart);
  memset(occ,0,sizeof(occ)); rebuild(); nsolp=0;
  for(int i=0;i<nbs;i++){Pl*P=&pls[bstate[i]];for(int j=0;j<7;j++)setocc(P->r[j]*W+__builtin_ctzll(P->b[j]),1);solp[nsolp++]=bstate[i];}
  int cur=nsolp;
  memcpy(bestp,solp,sizeof(int)*nsolp);nbest=nsolp;
  fprintf(stderr,"init %d\n",cur); save(OUTF);
  long long it=0; int remlist[400];
  while(el()<tlim){
    it++;
    int s;
    {int r=rnd()%100; if(r<70)s=5+(int)(rnd()%13); else if(r<93)s=14+(int)(rnd()%12); else s=26+(int)(rnd()%10);}
    int x0,y0;
    if((rnd()&3)!=0){
      int tries=0,c=-1;
      while(tries<200){int cc=(int)(rnd()%N);if(!occ[cc]){c=cc;break;}tries++;}
      if(c<0){x0=(int)(rnd()%(W-s+1));y0=(int)(rnd()%(H-s+1));}
      else{int cx=c%W,cy=c/W;x0=cx-s/2;y0=cy-s/2;if(x0<0)x0=0;if(y0<0)y0=0;if(x0>W-s)x0=W-s;if(y0>H-s)y0=H-s;}
    } else {x0=(int)(rnd()%(W-s+1));y0=(int)(rnd()%(H-s+1));}
    int x1=x0+s-1,y1=y0+s-1;
    /* remove pieces intersecting rect; compute bbox of removed */
    int kept=0,nrem=0,bx0=99,by0=99,bx1=-1,by1=-1;
    for(int i=0;i<nsolp;i++){
      Pl*P=&pls[solp[i]];
      if(P->x1<x0||P->x0>x1||P->y1<y0||P->y0>y1){solp[kept++]=solp[i];}
      else{
        remlist[nrem++]=solp[i];
        if(P->x0<bx0)bx0=P->x0;if(P->x1>bx1)bx1=P->x1;if(P->y0<by0)by0=P->y0;if(P->y1>by1)by1=P->y1;
        for(int j=0;j<7;j++)setocc(P->r[j]*W+__builtin_ctzll(P->b[j]),0);
      }
    }
    nsolp=kept;
    if(nrem==0)continue;
    rx0=bx0;ry0=by0;rx1=bx1;ry1=by1;
    int added=fillrect();
    int acc=0;
    if(nsolp>=cur)acc=1;
    else {int d=cur-nsolp; if(d<=3 && (rnd()%1000) < (unsigned)(900.0/(d*d))) acc=1;}
    if(acc){
      cur=nsolp;
      if(nsolp>nbest){memcpy(bestp,solp,sizeof(int)*nsolp);nbest=nsolp;save(OUTF);fprintf(stderr,"it=%lld best=%d t=%.1f\n",it,nbest,el());}
    } else {
      for(int i=0;i<added;i++){Pl*P=&pls[solp[nsolp-1-i]];for(int j=0;j<7;j++)setocc(P->r[j]*W+__builtin_ctzll(P->b[j]),0);}
      nsolp=kept;
      for(int i=0;i<nrem;i++){Pl*P=&pls[remlist[i]];for(int j=0;j<7;j++)setocc(P->r[j]*W+__builtin_ctzll(P->b[j]),1);solp[nsolp++]=remlist[i];}
      cur=nsolp;
    }
  }
  fprintf(stderr,"done best=%d it=%lld\n",nbest,it);
  save(OUTF);
  return 0;
}
