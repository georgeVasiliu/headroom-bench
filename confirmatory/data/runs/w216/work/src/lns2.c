#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
static const int SH[8][7][2] = {
 {{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}},
 {{0,0},{0,1},{0,2},{0,3},{1,2},{2,2},{2,3}},
 {{0,0},{0,1},{1,1},{2,0},{2,1},{2,2},{2,3}},
 {{0,0},{0,2},{1,0},{1,1},{1,2},{2,0},{3,0}},
 {{0,0},{0,2},{1,0},{1,1},{1,2},{2,2},{3,2}},
 {{0,0},{1,0},{2,0},{2,1},{2,2},{3,0},{3,2}},
 {{0,2},{0,3},{1,2},{2,0},{2,1},{2,2},{2,3}},
 {{0,2},{1,2},{2,0},{2,1},{2,2},{3,0},{3,2}}
};
#define N 47
#define NN (N*N)
#define MAXP 17000
static int pc[MAXP][7];
static int pby[NN][56]; static int npby[NN];
static int nplace;
static int cover[NN];
static int cur[MAXP]; static int ncur;
static int bestn=0; static int bestsol[MAXP];
static unsigned long long rs;
static inline unsigned rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>32);}
static inline void placep(int p){ for(int t=0;t<7;t++) cover[pc[p][t]]=1; }
static inline void unplacep(int p){ for(int t=0;t<7;t++) cover[pc[p][t]]=0; }
static void save(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=0;i<bestn;i++){int p=bestsol[i];
    for(int t=0;t<7;t++) fprintf(f,"%d %d ",pc[p][t]%N,pc[p][t]/N);
    fprintf(f,"\n");}
  fclose(f);
}
static int fc[1200]; static int nfc;
static void refill(int x0,int y0,int w,int h){
  nfc=0;
  for(int y=y0;y<y0+h;y++)for(int x=x0;x<x0+w;x++){int q=y*N+x;if(!cover[q])fc[nfc++]=q;}
  while(nfc>0){
    int bi=-1,bn=1000000;
    for(int i=0;i<nfc;i++){
      int c=fc[i]; int cnt=0;
      for(int t=0;t<npby[c];t++){
        int p=pby[c][t];int ok=1;
        for(int u=0;u<7;u++){int q=pc[p][u];int yy=q/N,xx=q%N; if(cover[q]||xx<x0||xx>=x0+w||yy<y0||yy>=y0+h){ok=0;break;}}
        if(ok)cnt++;
      }
      if(cnt<bn){bn=cnt;bi=i;if(cnt==0)break;}
    }
    if(bn==0){ fc[bi]=fc[--nfc]; continue; }
    int c=fc[bi];
    int cand[56],k=0;
    for(int t=0;t<npby[c];t++){
      int p=pby[c][t];int ok=1;
      for(int u=0;u<7;u++){int q=pc[p][u];int yy=q/N,xx=q%N; if(cover[q]||xx<x0||xx>=x0+w||yy<y0||yy>=y0+h){ok=0;break;}}
      if(ok)cand[k++]=p;
    }
    int p=cand[rnd()%k];
    placep(p); cur[ncur++]=p;
    for(int i=0;i<nfc;i++) if(cover[fc[i]]){fc[i]=fc[--nfc];i--;}
  }
}
int main(int argc,char**argv){
  rs=argc>1?strtoull(argv[1],0,10):1;
  double tlim=argc>2?atof(argv[2]):30.0;
  int rmin=argc>3?atoi(argv[3]):8, rmax=argc>4?atoi(argv[4]):16;
  memset(npby,0,sizeof(npby));
  nplace=0;
  for(int s=0;s<8;s++)for(int y=0;y<N;y++)for(int x=0;x<N;x++){
    int cells[7],bad=0;
    for(int t=0;t<7;t++){int px=x+SH[s][t][0],py=y+SH[s][t][1];
      if(px<0||px>=N||py<0||py>=N){bad=1;break;} cells[t]=py*N+px;}
    if(bad)continue;
    for(int i=0;i<7&&!bad;i++)for(int j=i+1;j<7;j++)if(cells[i]==cells[j])bad=1;
    if(bad)continue;
    for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(cells[j]<cells[i]){int t2=cells[i];cells[i]=cells[j];cells[j]=t2;}
    int ex=0;
    for(int k2=0;k2<nplace&&!ex;k2++){int same=1;for(int t=0;t<7;t++)if(pc[k2][t]!=cells[t]){same=0;break;}if(same)ex=1;}
    if(ex)continue;
    for(int t=0;t<7;t++)pc[nplace][t]=cells[t];
    for(int t=0;t<7;t++)pby[cells[t]][npby[cells[t]]++]=nplace;
    nplace++;
  }
  memset(cover,0,sizeof(cover));ncur=0;
  FILE*f=fopen("/work/pat_sol.txt","r");
  char line[512];
  while(fgets(line,sizeof(line),f)){
    int v[14];int n=0;char*p2=line;
    while(n<14){while(*p2==' ')p2++;if(*p2<'0'||*p2>'9')break;v[n++]=strtol(p2,&p2,10);}
    if(n<14)continue;
    int cells[7];for(int i=0;i<7;i++)cells[i]=v[2*i+1]*N+v[2*i];
    for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(cells[j]<cells[i]){int t2=cells[i];cells[i]=cells[j];cells[j]=t2;}
    int fd=-1;
    for(int k2=0;k2<nplace;k2++){int same=1;for(int t=0;t<7;t++)if(pc[k2][t]!=cells[t]){same=0;break;}if(same){fd=k2;break;}}
    placep(fd);cur[ncur++]=fd;
  }
  fclose(f);
  bestn=ncur;memcpy(bestsol,cur,sizeof(int)*ncur);
  printf("init %d\n",bestn);save("/work/lns_best.txt");
  clock_t t0=clock();long iter=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tlim){
    iter++;
    int w=rmin+rnd()%(rmax-rmin+1),h=rmin+rnd()%(rmax-rmin+1);
    int x0=rnd()%(N-w+1),y0=rnd()%(N-h+1);
    int nc2=0;
    for(int i=0;i<ncur;i++){
      int p=cur[i];int hit=0;
      for(int t=0;t<7;t++){int q=pc[p][t];int yy=q/N,xx=q%N;if(xx>=x0&&xx<x0+w&&yy>=y0&&yy<y0+h){hit=1;break;}}
      if(hit)unplacep(p);else cur[nc2++]=p;
    }
    ncur=nc2;
    refill(x0,y0,w,h);
    if(ncur>bestn){bestn=ncur;memcpy(bestsol,cur,sizeof(int)*ncur);save("/work/lns_best.txt");printf("best %d iter %ld\n",bestn,iter);fflush(stdout);}
  }
  printf("FINAL %d iters %ld\n",bestn,iter);
  return 0;
}
