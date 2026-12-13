#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 47
#define NC (N*N)
static const int PI[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
typedef struct{int x,y;}Pt;
static Pt shapes[8][7]; static int nsh=0;
static int cmppt(const void*a,const void*b){const Pt*p=a,*q=b;if(p->x!=q->x)return p->x-q->x;return p->y-q->y;}
static int eqs(Pt*a,Pt*b){for(int i=0;i<7;i++)if(a[i].x!=b[i].x||a[i].y!=b[i].y)return 0;return 1;}
static void addshape(Pt*c){Pt t[7],o[7];memcpy(t,c,sizeof t);qsort(t,7,sizeof(Pt),cmppt);
  int mx=t[0].x,my=t[0].y; for(int i=0;i<7;i++){if(t[i].x<mx)mx=t[i].x;if(t[i].y<my)my=t[i].y;}
  for(int i=0;i<7;i++){o[i].x=t[i].x-mx;o[i].y=t[i].y-my;}
  for(int i=0;i<nsh;i++)if(eqs(shapes[i],o))return; memcpy(shapes[nsh],o,sizeof o);nsh++;}
static int npl=0; static int plcell[20000][7];
static int *byc_start, *byc_list; /* CSR: placements covering each cell */
static unsigned char cov[NC];
static int covcnt=0;
static int bestn=0; static int bestsol[400]; static int stk[400]; static int stkn=0;
static long long nodes, nodelimit;
static unsigned long long rs=88172645463325252ULL;
static unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static int holesmax=4, holesused=0;
static FILE*outf;
static void save(){
  outf=fopen("sol.txt","w");
  for(int i=0;i<stkn;i++){int p=stk[i];for(int k=0;k<7;k++)fprintf(outf,"%d %d ",plcell[p][k]%N,plcell[p][k]/N);fprintf(outf,"\n");}
  fclose(outf);
}
static int order[20000];
static void dfs(int ptr){
  if(++nodes>nodelimit) return;
  while(ptr<NC && cov[ptr]) ptr++;
  if(ptr==NC){
    if(stkn>bestn){bestn=stkn;memcpy(bestsol,stk,sizeof(int)*stkn);save();fprintf(stderr,"BEST %d nodes %lld\n",bestn,nodes);}
    return;
  }
  int unc = NC-covcnt; /* uncovered cells */
  if(stkn>bestn){bestn=stkn;memcpy(bestsol,stk,sizeof(int)*stkn);save();fprintf(stderr,"BEST %d nodes %lld\n",bestn,nodes);}
  if(stkn + unc/7 <= bestn) return;
  /* free placements covering ptr */
  int cnt=0;
  for(int i=byc_start[ptr];i<byc_start[ptr+1];i++){
    int p=byc_list[i]; int ok=1;
    for(int k=0;k<7;k++) if(cov[plcell[p][k]]){ok=0;break;}
    if(ok) order[cnt++]=p;
  }
  for(int i=cnt-1;i>0;i--){int j=rnd()%(i+1);int t=order[i];order[i]=order[j];order[j]=t;}
  for(int q=0;q<cnt;q++){
    int p=order[q];
    for(int k=0;k<7;k++){cov[plcell[p][k]]=1;} covcnt+=7;
    stk[stkn++]=p;
    dfs(ptr+1);
    stkn--; covcnt-=7;
    for(int k=0;k<7;k++){cov[plcell[p][k]]=0;}
    if(nodes>nodelimit) return;
  }
  if(holesused<holesmax){ holesused++; cov[ptr]=1; covcnt++; dfs(ptr+1); covcnt--; cov[ptr]=0; holesused--; }
}
int main(int argc,char**argv){
  nodelimit = argc>1?atoll(argv[1]):10000000LL;
  rs = argc>2?strtoull(argv[2],0,10):88172645463325252ULL;
  holesmax = argc>3?atoi(argv[3]):4;
  Pt cur[7],tmp[7]; for(int i=0;i<7;i++){cur[i].x=PI[i][0];cur[i].y=PI[i][1];}
  for(int r=0;r<4;r++){for(int i=0;i<7;i++){tmp[i].x=cur[i].y;tmp[i].y=-cur[i].x;}memcpy(cur,tmp,sizeof tmp);addshape(cur);
    for(int i=0;i<7;i++){tmp[i].x=-cur[i].x;tmp[i].y=cur[i].y;}addshape(tmp);}
  for(int s=0;s<nsh;s++){
    int w=0,h=0;for(int i=0;i<7;i++){if(shapes[s][i].x+1>w)w=shapes[s][i].x+1;if(shapes[s][i].y+1>h)h=shapes[s][i].y+1;}
    for(int dx=0;dx+w<=N;dx++)for(int dy=0;dy+h<=N;dy++){
      for(int i=0;i<7;i++) plcell[npl][i]=(shapes[s][i].y+dy)*N+shapes[s][i].x+dx;
      npl++;
    }
  }
  fprintf(stderr,"nsh %d npl %d\n",nsh,npl);
  int cnt[NC]; memset(cnt,0,sizeof cnt);
  for(int p=0;p<npl;p++)for(int k=0;k<7;k++)cnt[plcell[p][k]]++;
  byc_start=malloc(sizeof(int)*(NC+1)); byc_list=malloc(sizeof(int)*npl*7);
  byc_start[0]=0; for(int c=0;c<NC;c++)byc_start[c+1]=byc_start[c]+cnt[c];
  int *fill=malloc(sizeof(int)*NC); memcpy(fill,byc_start,sizeof(int)*NC);
  for(int p=0;p<npl;p++)for(int k=0;k<7;k++) byc_list[fill[plcell[p][k]]++]=p;
  memset(cov,0,sizeof cov); covcnt=0; stkn=0; bestn=0; nodes=0;
  dfs(0);
  fprintf(stderr,"done best %d nodes %lld\n",bestn,nodes);
  return 0;
}
