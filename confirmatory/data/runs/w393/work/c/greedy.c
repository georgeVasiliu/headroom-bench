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
static int bbx0[MAXP],bbx1[MAXP],bby0[MAXP],bby1[MAXP];
static int *clist[NC]; static int ccnt[NC]; static int ccap[NC];
static unsigned int rngs=12345;
static inline unsigned int rnd(){rngs^=rngs<<13;rngs^=rngs>>17;rngs^=rngs<<5;return rngs;}
static int occ[NC];
static int counts[NC]; static char dead[MAXP];
static int placed[MAXP],nplaced;
static int bestp[MAXP][7]; static int nbest;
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
      bbx0[np]=dx;bbx1[np]=dx+mw;bby0[np]=dy;bby1[np]=dy+mh;
      for(int i=0;i<7;i++)pc[np][i]=(sh[s][i][0]+dx)*H+(sh[s][i][1]+dy);
      np++;
    }
  }
  for(int i=0;i<NC;i++){ccnt[i]=0;ccap[i]=64;clist[i]=malloc(sizeof(int)*64);}
  for(int p=0;p<np;p++)for(int i=0;i<7;i++){int c=pc[p][i];if(ccnt[c]==ccap[c]){ccap[c]*=2;clist[c]=realloc(clist[c],sizeof(int)*ccap[c]);}clist[c][ccnt[c]++]=p;}
}
static void recompute(){
  for(int i=0;i<NC;i++)counts[i]=0;
  for(int p=0;p<np;p++){dead[p]=0;int ok=1;for(int i=0;i<7;i++)if(occ[pc[p][i]]){ok=0;break;}if(!ok){dead[p]=1;continue;}for(int i=0;i<7;i++)counts[pc[p][i]]++;}
}
static void place(int p){
  for(int i=0;i<7;i++)occ[pc[p][i]]=1;
  placed[nplaced++]=p;
  for(int i=0;i<7;i++){int u=pc[p][i];for(int k=0;k<ccnt[u];k++){int q=clist[u][k];if(!dead[q]){dead[q]=1;for(int j=0;j<7;j++)counts[pc[q][j]]--;}}}
}
static void unplace(int p){
  for(int i=0;i<7;i++)occ[pc[p][i]]=0;
  nplaced--;
}
static void dump(){
  FILE*f=fopen("best_raw.txt","w");
  for(int i=0;i<nbest;i++){for(int j=0;j<7;j++){int c=bestp[i][j];fprintf(f,"%d %d ",c/H,c%H);}fprintf(f,"\n");}
  fclose(f);
  printf("new best %d\n",nbest);fflush(stdout);
}
static void greedy_fill(){
  while(1){
    int bi=-1,bc=1<<30;
    for(int c=0;c<NC;c++){if(occ[c])continue;if(counts[c]==0)continue;if(counts[c]<bc){bc=counts[c];bi=c;if(bc==1)break;}}
    if(bi<0)break;
    /* choose random feasible placement covering bi */
    int cand[256],ncd=0;
    for(int k=0;k<ccnt[bi];k++){int q=clist[bi][k];if(!dead[q]){cand[ncd++]=q;if(ncd==256)break;}}
    if(ncd==0){counts[bi]=0;continue;}
    int p=cand[rnd()%ncd];
    place(p);
  }
}
int main(int argc,char**argv){
  double t1=argc>1?atof(argv[1]):5.0, t2=argc>2?atof(argv[2]):10.0;
  rngs=(unsigned)(argc>3?atoi(argv[3]):12345);
  setup();
  fprintf(stderr,"np=%d\n",np);
  clock_t t0=clock();
  nbest=0;
  long long runs=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<t1){
    memset(occ,0,sizeof(occ));nplaced=0;recompute();greedy_fill();runs++;
    if(nplaced>nbest){nbest=nplaced;for(int i=0;i<nplaced;i++)memcpy(bestp[i],pc[placed[i]],sizeof(int)*7);dump();}
  }
  fprintf(stderr,"greedy runs=%lld best=%d\n",runs,nbest);
  /* ILS */
  clock_t t1c=clock();
  long long it=0,acc=0;
  int cur[4000][7];int ncur=0;
  for(int i=0;i<nbest;i++){memcpy(cur[i],bestp[i],sizeof(int)*7);}
  ncur=nbest;
  while((double)(clock()-t1c)/CLOCKS_PER_SEC<t2){
    it++;
    /* load state */
    memset(occ,0,sizeof(occ));
    for(int i=0;i<ncur;i++)for(int j=0;j<7;j++)occ[cur[i][j]]=1;
    /* pick window */
    int cx=(int)(rnd()%W),cy=(int)(rnd()%H);
    int rad=2+(int)(rnd()%5);
    int x0=cx-rad,x1=cx+rad,y0=cy-rad,y1=cy+rad;
    int rem[4000],nrem=0;
    int keep[4000],nkeep=0;
    for(int i=0;i<ncur;i++){
      int mnx=100,mxx=-1,mny=100,mxy=-1;
      for(int j=0;j<7;j++){int x=cur[i][j]/H,y=cur[i][j]%H;if(x<mnx)mnx=x;if(x>mxx)mxx=x;if(y<mny)mny=y;if(y>mxy)mxy=y;}
      if(mxx>=x0&&mnx<=x1&&mxy>=y0&&mny<=y1) rem[nrem++]=i; else keep[nkeep++]=i;
    }
    for(int i=0;i<nrem;i++)for(int j=0;j<7;j++)occ[cur[rem[i]][j]]=0;
    /* refill greedily */
    recompute();
    int before=nkeep;
    /* place kept pieces into state to maintain dead/counts properly: simplest: simulate by placing them */
    nplaced=0;
    for(int i=0;i<nkeep;i++){int p=-1;for(int j=0;j<np;j++){int ok=1;for(int k=0;k<7;k++){if(pc[j][k]!=cur[keep[i]][k]){ok=0;break;}}if(ok){p=j;break;}}
      if(p<0){fprintf(stderr,"ERR\n");exit(1);} place(p);}
    greedy_fill();
    if(nplaced>=(int)(nkeep+nrem)){
      /* accept */
      ncur=nplaced; for(int i=0;i<nplaced;i++)memcpy(cur[i],pc[placed[i]],sizeof(int)*7);
      acc++;
      if(ncur>nbest){nbest=ncur;for(int i=0;i<ncur;i++)memcpy(bestp[i],cur[i],sizeof(int)*7);dump();}
    } else if (nplaced>=nkeep){
      /* equal or better locally: accept sometimes */
      if((rnd()%4)==0){ncur=nplaced; for(int i=0;i<nplaced;i++)memcpy(cur[i],pc[placed[i]],sizeof(int)*7);}
    }
  }
  fprintf(stderr,"ILS it=%lld acc=%lld\n",it,acc);
  printf("FINAL best=%d\n",nbest);
  return 0;
}
