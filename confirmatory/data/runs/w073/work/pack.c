#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 47
typedef unsigned long long u64;
int ori[8][7][2]; int nori=0;
int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
typedef struct { int nrows, r0, ox, oy, bw, bh, id; u64 m[4]; int cells[7]; } Pl;
Pl pl[20000]; int npl=0;
u64 occ[N];
int active[4000]; int nact=0;
static unsigned long long rs=88172645463325252ULL;
static inline u64 rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
int bestcnt=0; int bestlist[4000]; int bestn=0;
void save(const char*path,int *list,int n){
  FILE*f=fopen(path,"w");
  for(int i=0;i<n;i++){ Pl*p=&pl[list[i]];
    for(int t=0;t<7;t++){ int x=p->ox+ori[p->id][t][0], y=p->oy+ori[p->id][t][1]; fprintf(f,"%d %d ",x,y);} fprintf(f,"\n"); }
  fclose(f);
}
void build(){
  int cur[7][2]; for(int i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
  for(int r=0;r<4;r++){
    for(int refl=0;refl<2;refl++){
      int t[7][2],mx=100,my=100;
      for(int i=0;i<7;i++){int x=cur[i][0],y=cur[i][1]; if(refl)x=-x; t[i][0]=x;t[i][1]=y; if(x<mx)mx=x; if(y<my)my=y;}
      int s[7][2]; for(int i=0;i<7;i++){s[i][0]=t[i][0]-mx;s[i][1]=t[i][1]-my;}
      for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(s[i][0]>s[j][0]||(s[i][0]==s[j][0]&&s[i][1]>s[j][1])){int a=s[i][0];s[i][0]=s[j][0];s[j][0]=a;a=s[i][1];s[i][1]=s[j][1];s[j][1]=a;}
      int dup=0; for(int k=0;k<nori;k++){int same=1;for(int i=0;i<7;i++) if(ori[k][i][0]!=s[i][0]||ori[k][i][1]!=s[i][1]){same=0;break;} if(same){dup=1;break;}}
      if(!dup){ for(int i=0;i<7;i++){ori[nori][i][0]=s[i][0];ori[nori][i][1]=s[i][1];} nori++; }
    }
    int t2[7][2]; for(int i=0;i<7;i++){t2[i][0]=cur[i][1];t2[i][1]=-cur[i][0];} for(int i=0;i<7;i++){cur[i][0]=t2[i][0];cur[i][1]=t2[i][1];}
  }
  for(int o=0;o<nori;o++){
    int bw=0,bh=0; for(int i=0;i<7;i++){if(ori[o][i][0]>bw)bw=ori[o][i][0]; if(ori[o][i][1]>bh)bh=ori[o][i][1];}
    for(int ox=0;ox+bw<N;ox++) for(int oy=0;oy+bh<N;oy++){
      Pl*p=&pl[npl]; p->id=o; p->ox=ox; p->oy=oy; p->bw=bw; p->bh=bh;
      int minr=99,maxr=-1;
      for(int t=0;t<7;t++){int x=ox+ori[o][t][0], y=oy+ori[o][t][1]; p->cells[t]=x*N+y; if(y<minr)minr=y; if(y>maxr)maxr=y;}
      p->r0=minr; p->nrows=maxr-minr+1;
      for(int k=0;k<4;k++) p->m[k]=0;
      for(int t=0;t<7;t++){int x=p->cells[t]/N,y=p->cells[t]%N; p->m[y-minr]|=1ULL<<x;}
      npl++;
    }
  }
}
int place_ok(Pl*p){ for(int k=0;k<p->nrows;k++) if(occ[p->r0+k]&p->m[k]) return 0; return 1; }
void do_place(Pl*p){ for(int k=0;k<p->nrows;k++) occ[p->r0+k]|=p->m[k]; }
void un_place(Pl*p){ for(int k=0;k<p->nrows;k++) occ[p->r0+k]&=~p->m[k]; }
int order[20000];
void greedy(int cnt_limit, int x0,int y0,int x1,int y1){ // fill region with placements inside [x0,x1)x[y0,y1)
  for(int i=0;i<npl;i++) order[i]=i;
  for(int i=npl-1;i>0;i--){int j=rnd()%(i+1); int t=order[i];order[i]=order[j];order[j]=t;}
  int lim = (cnt_limit>0? cnt_limit: npl);
  for(int ii=0;ii<lim;ii++){ int i=order[ii]; Pl*p=&pl[i];
    if(x0>=0){ if(p->ox<x0||p->oy<y0||p->ox+p->bw>=x1||p->oy+p->bh>=y1) continue; }
    if(place_ok(p)){ do_place(p); active[nact++]=i; } }
}
int main(int argc,char**argv){
  build();
  fprintf(stderr,"nori=%d npl=%d\n",nori,npl);
  double tlimit = argc>1? atof(argv[1]):30.0;
  clock_t t0=clock();
  int iter=0;
  // multi-start greedy
  for(int s=0;s<200;s++){
    memset(occ,0,sizeof(occ)); nact=0;
    greedy(0,-1,0,0,0);
    if(nact>bestcnt){ bestcnt=nact; memcpy(bestlist,active,sizeof(int)*nact); bestn=nact; save("best.txt",bestlist,bestn); fprintf(stderr,"greedy %d\n",bestcnt);}
    if((double)(clock()-t0)/CLOCKS_PER_SEC>tlimit*0.3) break;
  }
  // local search
  int stall=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tlimit){
    iter++;
    int w=6+rnd()%13, h=6+rnd()%13;
    int x0=rnd()%(N-w+1), y0=rnd()%(N-h+1);
    u64 wm=0; for(int x=x0;x<x0+w;x++) wm|=1ULL<<x;
    int removed[400]; int nrem=0;
    int newact[4000]; int nn=0;
    for(int i=0;i<nact;i++){ Pl*p=&pl[active[i]]; int inter=0;
      for(int k=0;k<p->nrows;k++){ int r=p->r0+k; if(r>=y0&&r<y0+h&&(p->m[k]&wm)){inter=1;break;} }
      if(inter) removed[nrem++]=active[i]; else newact[nn++]=active[i]; }
    for(int i=0;i<nrem;i++) un_place(&pl[removed[i]]);
    nact=nn;
    for(int i=0;i<nn;i++) active[i]=newact[i];
    int before=nact;
    greedy(0,x0,y0,x0+w,y0+h);
    if(nact>=before){ if(nact>bestcnt){ bestcnt=nact; memcpy(bestlist,active,sizeof(int)*nact); bestn=nact; save("best.txt",bestlist,bestn); fprintf(stderr,"iter %d -> %d\n",iter,bestcnt);} stall=0;}
    else { // revert
      for(int i=0;i<nact;i++) un_place(&pl[active[i]]);
      nact=nn; for(int i=0;i<nn;i++) active[i]=newact[i];
      for(int i=0;i<nn;i++) do_place(&pl[active[i]]);
      // re-add removed ones? they were removed; restore
      for(int i=0;i<nrem;i++){ do_place(&pl[removed[i]]); active[nact++]=removed[i]; }
      stall++;
    }
  }
  fprintf(stderr,"final best %d iters %d\n",bestcnt,iter);
  save("best.txt",bestlist,bestn);
  return 0;
}
