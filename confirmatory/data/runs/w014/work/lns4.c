#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define CELLS (N*N)
#define MAXPL 20000
#define MAXPC 400

static int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
int ori[8][7][2]; int nori=0;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(unsigned long long)n); }

void addori(int s[7][2]){
  int mx=99,my=99;
  for(int i=0;i<7;i++){if(s[i][0]<mx)mx=s[i][0]; if(s[i][1]<my)my=s[i][1];}
  int t[7][2];
  for(int i=0;i<7;i++){t[i][0]=s[i][0]-mx;t[i][1]=s[i][1]-my;}
  for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)
    if(t[j][0]<t[i][0]||(t[j][0]==t[i][0]&&t[j][1]<t[i][1])){int a=t[i][0],b=t[i][1];t[i][0]=t[j][0];t[i][1]=t[j][1];t[j][0]=a;t[j][1]=b;}
  for(int k=0;k<nori;k++){int eq=1;for(int i=0;i<7;i++)if(ori[k][i][0]!=t[i][0]||ori[k][i][1]!=t[i][1]){eq=0;break;}if(eq)return;}
  memcpy(ori[nori],t,sizeof(t)); nori++;
}
void build(){
  int cur[7][2]; memcpy(cur,P,sizeof(P));
  for(int r=0;r<4;r++){
    int nxt[7][2];
    for(int i=0;i<7;i++){nxt[i][0]=cur[i][1];nxt[i][1]=-cur[i][0];}
    addori(nxt);
    int mir[7][2];
    for(int i=0;i<7;i++){mir[i][0]=-nxt[i][0];mir[i][1]=nxt[i][1];}
    addori(mir);
    memcpy(cur,nxt,sizeof(nxt));
  }
}

int pc[MAXPL][7]; int npl=0;
int cs[CELLS+1], cl[MAXPL*7];
unsigned char occ[CELLS];
int owner[CELLS];
int cur[MAXPC][7]; int ncur=0;
int best[MAXPC][7]; int nbest=0;

void savebest(){
  FILE*f=fopen("best.txt","w");
  for(int i=0;i<nbest;i++){for(int j=0;j<7;j++) fprintf(f,"%d %d ",best[i][j]%N,best[i][j]/N); fprintf(f,"\n");}
  fclose(f);
}
void try_record(){
  if(ncur>nbest){ nbest=ncur; memcpy(best,cur,sizeof(int)*7*ncur); savebest(); }
}
int loadbest(){
  FILE*f=fopen("best.txt","r");
  if(!f) return 0;
  memset(occ,0,sizeof(occ)); for(int i=0;i<CELLS;i++) owner[i]=-1;
  ncur=0; int x,y;
  while(ncur<MAXPC-1){
    int cc[7]; int ok=1;
    for(int j=0;j<7;j++){ if(fscanf(f,"%d %d",&x,&y)!=2){ok=0;break;} cc[j]=y*N+x; }
    if(!ok) break;
    int good=1;
    for(int j=0;j<7;j++){ if(cc[j]<0||cc[j]>=CELLS||occ[cc[j]]){good=0;break;} }
    if(!good) break;
    memcpy(cur[ncur],cc,sizeof(cc));
    for(int j=0;j<7;j++){occ[cc[j]]=1; owner[cc[j]]=ncur;}
    ncur++;
  }
  fclose(f);
  return ncur;
}

/* periodic init */
int tpat[20][7]; int ntpat=0; int tpw=7,tph=14; int upat[20][7][2];
int loadpat(){
  FILE*f=fopen("torus.txt","r");
  if(!f) return 0;
  if(fscanf(f,"%d %d",&tpw,&tph)!=2){fclose(f);return 0;}
  int x,y;
  while(ntpat<20){
    int ok=1;
    for(int j=0;j<7;j++){ if(fscanf(f,"%d %d",&x,&y)!=2){ok=0;break;} tpat[ntpat][j]=y*tpw+x; }
    if(!ok)break;
    ntpat++;
  }
  fclose(f);
  for(int t=0;t<ntpat;t++){
    int xs[7],ys[7],mx=99,my=99;
    for(int j=0;j<7;j++){xs[j]=tpat[t][j]%tpw; ys[j]=tpat[t][j]/tpw; if(xs[j]<mx)mx=xs[j]; if(ys[j]<my)my=ys[j];}
    for(int j=0;j<7;j++){ if(xs[j]-mx>3) xs[j]-=tpw; if(ys[j]-my>3) ys[j]-=tph; }
    int x0=99,y0=99;
    for(int j=0;j<7;j++){ if(xs[j]<x0)x0=xs[j]; if(ys[j]<y0)y0=ys[j]; }
    for(int j=0;j<7;j++){ upat[t][j][0]=xs[j]-x0; upat[t][j][1]=ys[j]-y0; }
  }
  return ntpat;
}
void init_periodic(int ox,int oy){
  memset(occ,0,sizeof(occ));
  for(int i=0;i<CELLS;i++) owner[i]=-1;
  ncur=0;
  for(int i=-1;i<=8;i++)for(int j=-1;j<=5;j++){
    int bx=ox+i*tpw, by=oy+j*tph;
    for(int t=0;t<ntpat;t++){
      int ok=1; int cc[7];
      for(int j2=0;j2<7;j2++){
        int x=bx+upat[t][j2][0], y=by+upat[t][j2][1];
        if(x<0||x>=N||y<0||y>=N){ok=0;break;}
        cc[j2]=y*N+x; if(occ[cc[j2]]){ok=0;break;}
      }
      if(!ok) continue;
      memcpy(cur[ncur],cc,sizeof(cc));
      for(int j2=0;j2<7;j2++){occ[cc[j2]]=1; owner[cc[j2]]=ncur;}
      ncur++;
    }
  }
}
int greedy_rest(){
  for(int c=0;c<CELLS;c++){
    if(occ[c]) continue;
    int cand[64],nc=0;
    for(int k=cs[c];k<cs[c+1]&&nc<64;k++){
      int q=cl[k]; int ok=1;
      for(int j=0;j<7;j++) if(occ[pc[q][j]]){ok=0;break;}
      if(ok) cand[nc++]=q;
    }
    if(nc==0) continue;
    int pick=cand[rndi(nc)];
    memcpy(cur[ncur],pc[pick],sizeof(int)*7);
    for(int j=0;j<7;j++){occ[pc[pick][j]]=1; owner[pc[pick][j]]=ncur;}
    ncur++;
  }
  return ncur;
}

/* region DFS */
int rlist[1600]; int rn; int rmap[CELLS];
int fp[300][7]; int nfp=0; int bfp[300][7]; int nbfp=0;
long long nodes, nodelimit;
int order[1600];
int forcecell=-1;
int deg[CELLS];
int cmporder(const void*a,const void*b){ return deg[*(int*)a]-deg[*(int*)b]; }

void fdfs(int depth){
  if(nfp>nbfp){ nbfp=nfp; memcpy(bfp,fp,sizeof(int)*7*nfp); }
  if(nodes++>nodelimit) return;
  int fe=-1;
  if(depth==0 && forcecell>=0) fe=forcecell;
  else { for(int i=0;i<rn;i++){ int c=order[i]; if(!occ[c]){fe=c;break;} } }
  if(fe<0) return;
  int cnt=0;
  for(int i=0;i<rn;i++) if(!occ[rlist[i]]) cnt++;
  if(depth + cnt/7 <= nbfp) return;
  for(int k=cs[fe];k<cs[fe+1];k++){
    int q=cl[k]; int ok=1;
    for(int j=0;j<7;j++){int x=pc[q][j]; if(rmap[x]<0||occ[x]){ok=0;break;}}
    if(!ok) continue;
    for(int j=0;j<7;j++){occ[pc[q][j]]=1; fp[nfp][j]=pc[q][j];}
    nfp++;
    fdfs(depth+1);
    nfp--;
    for(int j=0;j<7;j++) occ[pc[q][j]]=0;
    if(nodes>nodelimit) return;
  }
  if(!(depth==0 && forcecell>=0)){
    occ[fe]=2;
    fdfs(depth);
    occ[fe]=0;
  }
}

int main(int argc,char**argv){
  build();
  double timelimit = argc>1?atof(argv[1]):60.0;
  unsigned long long seed = argc>2?strtoull(argv[2],0,10):1;
  int minreg = argc>3?atoi(argv[3]):5;
  int maxreg = argc>4?atoi(argv[4]):9;
  long long nodebase = argc>5?atoll(argv[5]):20000;
  rs=seed*6364136223846793005ULL+1442695040888963407ULL;
  for(int i=0;i<50;i++) rnd();
  for(int o=0;o<nori;o++){
    int w=0,h=0;
    for(int j=0;j<7;j++){if(ori[o][j][0]>w)w=ori[o][j][0]; if(ori[o][j][1]>h)h=ori[o][j][1];}
    for(int dx=0;dx+w<N;dx++)for(int dy=0;dy+h<N;dy++){
      for(int j=0;j<7;j++) pc[npl][j]=(ori[o][j][1]+dy)*N+(ori[o][j][0]+dx);
      npl++;
    }
  }
  int cnt[CELLS]; memset(cnt,0,sizeof(cnt));
  for(int p=0;p<npl;p++) for(int j=0;j<7;j++) cnt[pc[p][j]]++;
  cs[0]=0; for(int c=0;c<CELLS;c++) cs[c+1]=cs[c]+cnt[c];
  int fill[CELLS]; memcpy(fill,cs,sizeof(cnt));
  for(int p=0;p<npl;p++) for(int j=0;j<7;j++) cl[fill[pc[p][j]]++]=p;
  loadpat();
  clock_t t0=clock();
  int loaded=loadbest();
  printf("loaded=%d\n",loaded); fflush(stdout);
  nbest=ncur; memcpy(best,cur,sizeof(int)*7*ncur);
  if(ncur==0){
    /* periodic init + greedy, a few rounds */
    int bc=0;
    for(int round=0;round<300;round++){
      int ox=rndi(tpw), oy=rndi(tph);
      if(round==0){ox=0;oy=0;}
      if(ntpat) init_periodic(ox,oy);
      else { memset(occ,0,sizeof(occ)); for(int i=0;i<CELLS;i++)owner[i]=-1; ncur=0; }
      greedy_rest();
      if(ncur>bc){ bc=ncur; memcpy(best,cur,sizeof(int)*7*ncur); nbest=ncur; savebest(); }
      if((double)(clock()-t0)/CLOCKS_PER_SEC>timelimit*0.15) break;
    }
    printf("init best=%d\n",bc); fflush(stdout);
    loadbest();
    nbest=ncur; memcpy(best,cur,sizeof(int)*7*ncur);
  }

  static int rem[MAXPC]; static int remdata[MAXPC][7];
  static unsigned char mk[MAXPC];
  static int tmp[MAXPC][7];
  long long it=0, acc=0, eqacc=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < timelimit){
    it++;
    int w=minreg+rndi(maxreg-minreg+1), h=minreg+rndi(maxreg-minreg+1);
    int cx,cy;
    int mode=rndi(100);
    if(mode<45 && ncur>0){ int pid=rndi(ncur); int c=cur[pid][rndi(7)]; cx=c%N; cy=c/N; }
    else if(mode<75){
      /* anchor at an empty cell */
      int tries=0, c=-1;
      while(tries<40){ int d=rndi(CELLS); if(!occ[d]){c=d;break;} tries++; }
      if(c<0){ cx=rndi(N); cy=rndi(N);} else { cx=c%N; cy=c/N; }
    } else { cx=rndi(N); cy=rndi(N); }
    int x0=cx-rndi(w), y0=cy-rndi(h);
    for(int x=0;x<N;x++)for(int y=0;y<N;y++) rmap[x*N+y]=-1;
    for(int x=x0;x<x0+w;x++){ if(x<0||x>=N) continue; for(int y=y0;y<y0+h;y++){ if(y<0||y>=N) continue; rmap[y*N+x]=0; } }
    int nrem=0;
    for(int x=x0;x<x0+w;x++){ if(x<0||x>=N) continue; for(int y=y0;y<y0+h;y++){ if(y<0||y>=N) continue;
      int c=y*N+x; if(owner[c]>=0) mk[owner[c]]=1; } }
    for(int i=0;i<ncur;i++) if(mk[i]){ rem[nrem++]=i; mk[i]=0; }
    if(nrem==0||nrem>MAXPC-10) continue;
    for(int i=0;i<nrem;i++){ memcpy(remdata[i],cur[rem[i]],sizeof(int)*7);
      for(int j=0;j<7;j++){ int c=remdata[i][j]; occ[c]=0; owner[c]=-1; rmap[c]=0; } }
    { static unsigned char drop[MAXPC]; memset(drop,0,sizeof(drop)); for(int i=0;i<nrem;i++) drop[rem[i]]=1;
      int nt=0; for(int i=0;i<ncur;i++) if(!drop[i]){ memcpy(tmp[nt],cur[i],sizeof(int)*7); nt++; }
      memcpy(cur,tmp,sizeof(int)*7*nt); ncur=nt;
      for(int i=0;i<ncur;i++) for(int j=0;j<7;j++) owner[cur[i][j]]=i;
    }
    rn=0;
    for(int c=0;c<CELLS;c++) if(rmap[c]==0) rlist[rn++]=c;
    for(int i=0;i<rn;i++) order[i]=rlist[i];
    for(int i=0;i<rn;i++){
      int c=rlist[i],d=0;
      for(int k=cs[c];k<cs[c+1];k++){int q=cl[k];int ok=1;for(int j=0;j<7;j++){int x=pc[q][j];if(rmap[x]<0||occ[x]){ok=0;break;}} if(ok)d++;}
      deg[c]=d;
    }
    qsort(order,rn,sizeof(int),cmporder);
    forcecell=-1;
    if(rndi(100)<45){
      int tries=0;
      while(tries<60){ int d=rlist[rndi(rn)]; if(!occ[d]){forcecell=d;break;} tries++; }
    }
    nfp=0;nbfp=0;nodes=0;
    nodelimit = nodebase+200*nrem;
    fdfs(0);
    int accept=0;
    if(nbfp>=nrem) accept=1;
    else if(nbfp==nrem-1 && rndi(100)<45) accept=1;
    else if(nbfp==nrem-2 && rndi(1000)<40) accept=1;
    if(accept){
      acc++;
      if(nbfp<=nrem) eqacc++;
      for(int i=0;i<nbfp;i++){ memcpy(cur[ncur],bfp[i],sizeof(int)*7);
        for(int j=0;j<7;j++){occ[bfp[i][j]]=1; owner[bfp[i][j]]=ncur;} ncur++; }
      if(ncur>nbest){ nbest=ncur; memcpy(best,cur,sizeof(int)*7*ncur); savebest();
        printf("best=%d it=%lld t=%.1f\n",nbest,it,(double)(clock()-t0)/CLOCKS_PER_SEC); fflush(stdout); }
    } else {
      for(int i=0;i<nrem;i++){ memcpy(cur[ncur],remdata[i],sizeof(int)*7);
        for(int j=0;j<7;j++){occ[remdata[i][j]]=1; owner[remdata[i][j]]=ncur;} ncur++; }
    }
  }
  printf("final best=%d iters=%lld acc=%lld t=%.1f\n",nbest,it,acc,(double)(clock()-t0)/CLOCKS_PER_SEC);
  return 0;
}
