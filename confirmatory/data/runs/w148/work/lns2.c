#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <stdint.h>

#define W 47
#define H 47
#define N (W*H)
#define MAXP 400
#define MAXPL 20000

static uint64_t FULLM = ((uint64_t)1<<W)-1;
static uint64_t brd[H];

int shape[8][7][2]; int nsh; int sw[8],sh[8];
int pc[MAXP][7]; int P=0;
int bestn=0; int bestpc[MAXP][7];

static unsigned long long rs=88172645463325252ULL;
static unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static int rndi(int n){return (int)(rnd()%(unsigned)n);}

clock_t t0; double tl;

void norm(int s[7][2],int o[7][2]){int mx=1<<30,my=1<<30,i;for(i=0;i<7;i++){if(s[i][0]<mx)mx=s[i][0];if(s[i][1]<my)my=s[i][1];}for(i=0;i<7;i++){o[i][0]=s[i][0]-mx;o[i][1]=s[i][1]-my;}}
void gen(){
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int cur[7][2],t[7][2],i,j;
  for(i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
  nsh=0;
  for(int r=0;r<4;r++){
    for(i=0;i<7;i++){t[i][0]=cur[i][1];t[i][1]=-cur[i][0];}
    for(i=0;i<7;i++){cur[i][0]=t[i][0];cur[i][1]=t[i][1];}
    for(int m=0;m<2;m++){
      int s2[7][2];for(i=0;i<7;i++){s2[i][0]=m?-cur[i][0]:cur[i][0];s2[i][1]=cur[i][1];}
      int o[7][2];norm(s2,o);int dup=0;
      for(int k=0;k<nsh;k++){int cnt=0;for(i=0;i<7;i++)for(j=0;j<7;j++)if(o[i][0]==shape[k][j][0]&&o[i][1]==shape[k][j][1]){cnt++;break;}if(cnt==7)dup=1;}
      if(!dup){for(i=0;i<7;i++){shape[nsh][i][0]=o[i][0];shape[nsh][i][1]=o[i][1];}nsh++;}
    }
  }
  for(int s=0;s<nsh;s++){int mw=0,mh=0;for(i=0;i<7;i++){if(shape[s][i][0]>mw)mw=shape[s][i][0];if(shape[s][i][1]>mh)mh=shape[s][i][1];}sw[s]=mw+1;sh[s]=mh+1;}
}

/* placements */
typedef struct { int y; uint64_t m[4]; int s,ox,oy; int cells[7]; } Pl;
Pl pl[MAXPL]; int npl=0;
int cs[N+1]; int cl[MAXPL*7];

void buildpl(){
  npl=0;
  for(int s=0;s<nsh;s++)for(int oy=0;oy+sh[s]<=H;oy++)for(int ox=0;ox+sw[s]<=W;ox++){
    Pl*p=&pl[npl]; p->s=s;p->ox=ox;p->oy=oy;p->y=oy;
    memset(p->m,0,sizeof p->m);
    for(int i=0;i<7;i++){
      int x=ox+shape[s][i][0], y=oy+shape[s][i][1];
      p->m[y-oy] |= (uint64_t)1<<x;
      p->cells[i]=y*W+x;
    }
    npl++;
  }
  memset(cs,0,sizeof cs);
  for(int p=0;p<npl;p++)for(int i=0;i<7;i++)cs[pl[p].cells[i]+1]++;
  for(int i=0;i<N;i++)cs[i+1]+=cs[i];
  int *fill=malloc(sizeof(int)*N); memset(fill,0,sizeof(int)*N);
  for(int p=0;p<npl;p++)for(int i=0;i<7;i++){int c=pl[p].cells[i];cl[cs[c]+fill[c]++]=p;}
  free(fill);
}
int fitspl(Pl*p){
  int ny=sh[p->s];
  for(int i=0;i<ny;i++) if(brd[p->y+i]&p->m[i]) return 0;
  return 1;
}
void applypl(Pl*p,int v){int ny=sh[p->s];for(int i=0;i<ny;i++){if(v)brd[p->y+i]|=p->m[i];else brd[p->y+i]&=~p->m[i];}}

/* DFS max coverage */
int curcnt,afree,bestiter,itern; int iterpc[MAXP][7];
long long nodes,nodecap;
int rec(int pos){
  nodes++;
  if(nodes>nodecap) return 0;
  if(curcnt + afree/7 <= bestiter) return 0;
  while(pos<N){ int y=pos/W; if(!((brd[y]>>(pos%W))&1)) break; pos++; }
  if(pos>=N){ if(curcnt>bestiter){bestiter=curcnt;memcpy(iterpc,pc,sizeof(int)*7*curcnt);itern=curcnt;} return 0; }
  for(int k=cs[pos];k<cs[pos+1];k++){
    Pl*p=&pl[cl[k]];
    if(!fitspl(p)) continue;
    applypl(p,1);
    for(int i=0;i<7;i++)pc[curcnt][i]=p->cells[i];
    curcnt++; afree-=7;
    rec(pos+1);
    curcnt--; afree+=7;
    applypl(p,0);
  }
  afree--;
  rec(pos+1);
  afree++;
  return 0;
}

void snapshot(){bestn=P;memcpy(bestpc,pc,sizeof(int)*7*P);}
void savefile(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<bestn;i++){for(int j=0;j<7;j++)fprintf(f,"%d %d ",bestpc[i][j]%W,bestpc[i][j]/W);fprintf(f,"\n");}
  fclose(f);
}

/* torus 7x14 pattern */
#define TW 7
#define TH 14
int tsh[64],tox[64],toy[64],tnt=0;
int tcell[TW*TH]; int tplc[3000][7]; int tpln=0; int tpls[3000],tplox[3000],tploy[3000];
int tstart[TW*TH+1],tlist[3000*7];
int trec(int depth){
  int i=0;while(i<TW*TH&&tcell[i])i++;
  if(i>=TW*TH){tnt=depth;return 1;}
  for(int k=tstart[i];k<tstart[i+1];k++){
    int p=tlist[k]; int *cc=tplc[p]; int ok=1;
    for(int j=0;j<7;j++) if(tcell[cc[j]]) {ok=0;break;}
    if(!ok)continue;
    for(int j=0;j<7;j++)tcell[cc[j]]=1;
    tsh[depth]=tpls[p];tox[depth]=tplox[p];toy[depth]=tploy[p];
    if(trec(depth+1))return 1;
    for(int j=0;j<7;j++)tcell[cc[j]]=0;
  }
  return 0;
}
int buildtorus(){
  tpln=0;
  for(int s=0;s<nsh;s++)for(int ox=0;ox<TW;ox++)for(int oy=0;oy<TH;oy++){
    int m[7][2],dup=0;
    for(int i=0;i<7;i++){m[i][0]=(ox+shape[s][i][0])%TW;m[i][1]=(oy+shape[s][i][1])%TH;}
    for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(m[i][0]==m[j][0]&&m[i][1]==m[j][1])dup=1;
    if(dup)continue;
    for(int i=0;i<7;i++)tplc[tpln][i]=m[i][1]*TW+m[i][0];
    tpls[tpln]=s;tplox[tpln]=ox;tploy[tpln]=oy;tpln++;
  }
  int cnt[TW*TH];memset(cnt,0,sizeof cnt);
  for(int p=0;p<tpln;p++)for(int j=0;j<7;j++)cnt[tplc[p][j]]++;
  tstart[0]=0;for(int i=0;i<TW*TH;i++)tstart[i+1]=tstart[i]+cnt[i];
  int fill[TW*TH];memset(fill,0,sizeof fill);
  for(int p=0;p<tpln;p++)for(int j=0;j<7;j++){int c=tplc[p][j];tlist[tstart[c]+fill[c]++]=p;}
  memset(tcell,0,sizeof tcell);
  tnt=0;
  return trec(0);
}
int main(int argc,char**argv){
  tl=atof(argv[1]);
  long long cap=atoll(argv[2]);
  gen(); buildpl();
  if(!buildtorus()){printf("no torus\n");return 1;}
  memset(brd,0,sizeof brd); P=0;
  /* load existing best if present */
  FILE*f=fopen("best.txt","r");
  int loaded=0;
  if(f){
    int v[14]; int n=0;
    while(1){
      n=0;
      while(n<14){int r=fscanf(f,"%d",&v[n]); if(r!=1)break; n++;}
      if(n<14)break;
      int ok=1;
      for(int i=0;i<7;i++){int x=v[2*i],y=v[2*i+1];if(x<0||x>=W||y<0||y>=H)ok=0;}
      if(!ok)break;
      int cells[7];
      for(int i=0;i<7;i++){int x=v[2*i],y=v[2*i+1];cells[i]=y*W+x;}
      /* verify shape */
      int mnx=99,mny=99;for(int i=0;i<7;i++){if(v[2*i]<mnx)mnx=v[2*i];if(v[2*i+1]<mny)mny=v[2*i+1];}
      int s2[7][2],o[7][2];
      for(int i=0;i<7;i++){s2[i][0]=v[2*i]-mnx;s2[i][1]=v[2*i+1]-mny;}
      int match=0;
      for(int s=0;s<nsh;s++){int c=0;for(int i=0;i<7;i++)for(int j=0;j<7;j++)if(shape[s][j][0]==s2[i][0]&&shape[s][j][1]==s2[i][1]){c++;break;}if(c==7)match=1;}
      if(!match){ok=0;}
      for(int i=0;i<7&&ok;i++){int y=cells[i]/W,x=cells[i]%W;if((brd[y]>>x)&1)ok=0;}
      if(!ok)break;
      for(int i=0;i<7;i++){int y=cells[i]/W,x=cells[i]%W;brd[y]|=(uint64_t)1<<x;pc[P][i]=cells[i];}
      P++;
    }
    fclose(f);
    loaded=P;
  }
  if(!loaded){
    int bestc=-1,btx=0,bty=0;
    for(int dx=0;dx<TW;dx++)for(int dy=0;dy<TH;dy++){
      memset(brd,0,sizeof brd); int c=0;
      for(int b=-1;b<5;b++)for(int a=-1;a<9;a++)for(int t=0;t<tnt;t++){
        int ox=tox[t]+a*TW+dx, oy=toy[t]+b*TH+dy;
        if(ox<0||oy<0||ox+sw[tsh[t]]>W||oy+sh[tsh[t]]>H) continue;
        Pl tmp; tmp.s=tsh[t];tmp.ox=ox;tmp.oy=oy;tmp.y=oy;memset(tmp.m,0,sizeof tmp.m);
        for(int i=0;i<7;i++){int x=ox+shape[tsh[t]][i][0],y=oy+shape[tsh[t]][i][1];tmp.m[y-oy]|=(uint64_t)1<<x;tmp.cells[i]=y*W+x;}
        if(!fitspl(&tmp))continue;
        applypl(&tmp,1); c++;
      }
      if(c>bestc){bestc=c;btx=dx;bty=dy;}
    }
    printf("best phase %d %d -> %d\n",btx,bty,bestc);
    memset(brd,0,sizeof brd); P=0;
    for(int b=-1;b<5;b++)for(int a=-1;a<9;a++)for(int t=0;t<tnt;t++){
      int ox=tox[t]+a*TW+btx, oy=toy[t]+b*TH+bty;
      if(ox<0||oy<0||ox+sw[tsh[t]]>W||oy+sh[tsh[t]]>H) continue;
      Pl tmp; tmp.s=tsh[t];tmp.ox=ox;tmp.oy=oy;tmp.y=oy;memset(tmp.m,0,sizeof tmp.m);
      for(int i=0;i<7;i++){int x=ox+shape[tsh[t]][i][0],y=oy+shape[tsh[t]][i][1];tmp.m[y-oy]|=(uint64_t)1<<x;tmp.cells[i]=y*W+x;}
      if(!fitspl(&tmp))continue;
      applypl(&tmp,1);
      for(int i=0;i<7;i++)pc[P][i]=tmp.cells[i];
      P++;
    }
  }
  snapshot();
  printf("start P=%d (loaded %d)\n",P,loaded); fflush(stdout);
  savefile("best.txt");
  t0=clock();
  if(argc>3&&atoi(argv[3])==2){
    int Y0=atoi(argv[4]);
    /* remove all pieces with any cell in y>=Y0 */
    int keep=0;
    for(int id=0;id<P;id++){
      int hit=0; for(int j=0;j<7;j++) if(pc[id][j]/W>=Y0) hit=1;
      if(hit){for(int j=0;j<7;j++){int c=pc[id][j];brd[c/W]&=~((uint64_t)1<<(c%W));}}
      else {for(int j=0;j<7;j++)pc[keep][j]=pc[id][j];keep++;}
    }
    P=keep;
    for(int y=0;y<Y0;y++) brd[y]=FULLM;
    int fr=0; for(int i=0;i<N;i++) if(!((brd[i/W]>>(i%W))&1)) fr++;
    printf("Ptop=%d free=%d\n",P,fr);
    afree=fr; curcnt=P; bestiter=P; itern=P; nodes=0; nodecap=cap;
    rec(0);
    printf("itern=%d nodes=%lld\n",itern,nodes);
    if(itern>P){for(int i=0;i<itern;i++)for(int j=0;j<7;j++){int c=iterpc[i][j];brd[c/W]|=(uint64_t)1<<(c%W);}memcpy(pc,iterpc,sizeof(int)*7*itern);P=itern;}
    snapshot(); savefile("best2.txt");
    printf("total %d\n",P);
    return 0;
  }
  if(argc>3&&atoi(argv[3])==1){
    /* block interior x<42 && y<42, then max-coverage the L */
    for(int y=0;y<42;y++) for(int x=0;x<42;x++) brd[y]|=(uint64_t)1<<x;
    int fr=0; for(int i=0;i<N;i++) if(!((brd[i/W]>>(i%W))&1)) fr++;
    printf("free in L: %d  P=%d\n",fr,P);
    afree=fr; curcnt=P; bestiter=P; itern=P; nodes=0; nodecap=cap;
    rec(0);
    printf("after L dfs: itern=%d nodes=%lld\n",itern,nodes);
    if(itern>P){ for(int i=0;i<itern;i++)for(int j=0;j<7;j++){int c=iterpc[i][j];brd[c/W]|=(uint64_t)1<<(c%W);} memcpy(pc,iterpc,sizeof(int)*7*itern); P=itern; }
    snapshot(); savefile("best.txt");
    printf("total %d\n",P);
    return 0;
  }
  long long iters=0;
  int nfree=0;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>tl) break;
    iters++;
    /* free cell list */
    static int ec[N]; int nec=0;
    for(int i=0;i<N;i++) if(!((brd[i/W]>>(i%W))&1)) ec[nec++]=i;
    if(nec==0) break;
    int t=rndi(nec); int cx=ec[t]%W, cy=ec[t]/W;
    int szw=8+rndi(9), szh=8+rndi(9);
    if(rnd()&1){ szw=W; } else { szh=H; }
    int x0=cx-rndi(szw), y0=cy-rndi(szh);
    if(x0<0)x0=0; if(y0<0)y0=0; if(x0+szw>W)x0=W-szw; if(y0+szh>H)y0=H-szh;
    /* snapshot */
    uint64_t sb[H]; memcpy(sb,brd,sizeof brd);
    int spc[MAXP][7]; memcpy(spc,pc,sizeof pc); int sP=P;
    /* remove pieces intersecting window + clear window */
    int keep=0;
    static char act[N];
    memset(act,0,sizeof act);
    for(int y=y0;y<y0+szh;y++)for(int x=x0;x<x0+szw;x++) act[y*W+x]=1;
    for(int id=0;id<P;id++){
      int hit=0;
      for(int j=0;j<7;j++){int y=pc[id][j]/W,x=pc[id][j]%W;if(x>=x0&&x<x0+szw&&y>=y0&&y<y0+szh){hit=1;break;}}
      if(hit){ for(int j=0;j<7;j++){int c=pc[id][j];act[c]=1;brd[c/W]&=~((uint64_t)1<<(c%W));} }
      else { for(int j=0;j<7;j++)pc[keep][j]=pc[id][j]; keep++; }
    }
    P=keep;
    for(int y=y0;y<y0+szh;y++)for(int x=x0;x<x0+szw;x++) brd[y]&=~((uint64_t)1<<x);
    /* block all free cells not in act */
    for(int i=0;i<N;i++) if(act[i]==0 && !((brd[i/W]>>(i%W))&1)) brd[i/W]|=(uint64_t)1<<(i%W);
    afree=0; for(int i=0;i<N;i++) if(!((brd[i/W]>>(i%W))&1)) afree++;
    curcnt=P; bestiter=P; itern=P;
    nodes=0; nodecap=cap;
    rec(0);
    if(itern<=P && (rnd()&1)){ /* diversify: accept any rearrangement */
      curcnt=P; bestiter=P-1; itern=P; nodes=0; nodecap=cap/8;
      rec(0);
    }
    if(itern>P || (itern==P && (rnd()&1))){
      memcpy(brd,sb,sizeof brd);
      for(int id=0;id<P;id++)for(int j=0;j<7;j++){int c=pc[id][j];brd[c/W]&=~((uint64_t)1<<(c%W));}
      for(int i=0;i<itern;i++)for(int j=0;j<7;j++){int c=iterpc[i][j];brd[c/W]|=(uint64_t)1<<(c%W);}
      memcpy(pc,iterpc,sizeof(int)*7*itern); P=itern;
    } else {
      memcpy(brd,sb,sizeof brd); memcpy(pc,spc,sizeof pc); P=sP;
    }
    if(P>bestn){ snapshot(); savefile("best.txt"); printf("it %lld best %d t=%.2f\n",iters,P,(double)(clock()-t0)/CLOCKS_PER_SEC); fflush(stdout);}
  }
  printf("final %d iters %lld\n",bestn,iters);
  savefile("best.txt");
  return 0;
}
