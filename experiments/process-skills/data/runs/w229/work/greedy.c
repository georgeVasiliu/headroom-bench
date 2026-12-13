#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define MAXPL 40000
#define W ((NC+63)/64)

static unsigned long long pl[MAXPL][W];
static int npl=0;
static int plcellcount[MAXPL];
/* per-cell list of placements */
static int *cellpl[NC]; static int cellpln[NC];
static unsigned long long occ[W];
static int bestp=-1;
static int bestlist[MAXPL], nbest;
static int curlist[MAXPL], ncur;
static int dead[NC];

static unsigned long long rngstate=88172645463325252ULL;
static unsigned long long rnd(void){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate; }

static int pcells[8][7][2]; static int nshapes=0;
void norm(int s[7][2], int out[7][2]){
  int mx=1000,my=1000;
  for(int i=0;i<7;i++){ if(s[i][0]<mx)mx=s[i][0]; if(s[i][1]<my)my=s[i][1]; }
  for(int i=0;i<7;i++){ out[i][0]=s[i][0]-mx; out[i][1]=s[i][1]-my; }
  for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)
    if(out[j][0]<out[i][0]||(out[j][0]==out[i][0]&&out[j][1]<out[i][1])){
      int tx=out[i][0],ty=out[i][1]; out[i][0]=out[j][0]; out[i][1]=out[j][1]; out[j][0]=tx; out[j][1]=ty; }
}
int same(int a[7][2],int b[7][2]){ for(int i=0;i<7;i++) if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1]) return 0; return 1; }

int main(int argc,char**argv){
  int iters=atoi(argv[1]);
  const char*outpath=argv[2];
  double tl=atof(argv[3]);
  double t0=(double)clock()/CLOCKS_PER_SEC;
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int cur[7][2], refl[7][2], tmp[7][2];
  for(int i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
  for(int rot=0;rot<4;rot++){
    for(int m=0;m<2;m++){
      for(int i=0;i<7;i++){ refl[i][0]= m? -cur[i][0] : cur[i][0]; refl[i][1]=cur[i][1]; }
      int nz[7][2]; norm(refl,nz);
      int dup=0; for(int k=0;k<nshapes;k++) if(same(pcells[k],nz)){dup=1;break;}
      if(!dup){ for(int i=0;i<7;i++){pcells[nshapes][i][0]=nz[i][0];pcells[nshapes][i][1]=nz[i][1];} nshapes++; }
    }
    for(int i=0;i<7;i++){ tmp[i][0]=cur[i][1]; tmp[i][1]=-cur[i][0]; }
    for(int i=0;i<7;i++){ cur[i][0]=tmp[i][0]; cur[i][1]=tmp[i][1]; }
  }
  for(int s=0;s<nshapes;s++){
    int mw=0,mh=0;
    for(int i=0;i<7;i++){ if(pcells[s][i][0]>mw)mw=pcells[s][i][0]; if(pcells[s][i][1]>mh)mh=pcells[s][i][1]; }
    for(int dx=0;dx+mw<N;dx++) for(int dy=0;dy+mh<N;dy++){
      memset(pl[npl],0,sizeof(pl[npl]));
      for(int i=0;i<7;i++){ int c=(pcells[s][i][0]+dx)*N+(pcells[s][i][1]+dy); pl[npl][c>>6]|=1ULL<<(c&63); }
      npl++;
    }
  }
  for(int i=0;i<NC;i++){ cellpl[i]=malloc(sizeof(int)*64); cellpln[i]=0; }
  for(int p=0;p<npl;p++){
    for(int w=0;w<W;w++){ unsigned long long m=pl[p][w]; while(m){ int b=__builtin_ctzll(m); m&=m-1; int c=w*64+b;
        if(cellpln[c]<64) cellpl[c][cellpln[c]++]=p; } }
  }
  fprintf(stderr,"npl=%d\n",npl);
  for(int it=0;it<iters;it++){
    if(((double)clock()/CLOCKS_PER_SEC)-t0>tl) break;
    memset(occ,0,sizeof(occ)); memset(dead,0,sizeof(dead)); ncur=0;
    rngstate = 88172645463325252ULL + it*2654435761ULL + 12345;
    while(1){
      /* MRV: find empty, non-dead cell with fewest legal placements */
      int bestc=-1,bestn=1000000; int bestpl[MAXPL]; int nb=0;
      for(int c=0;c<NC;c++){
        if(dead[c]) continue;
        if(occ[c>>6]>>(c&63)&1) continue;
        int cnt=0; static int tmp2[64];
        for(int k=0;k<cellpln[c];k++){ int p=cellpl[c][k]; int ok=1;
          for(int w=0;w<W;w++) if(pl[p][w]&occ[w]){ok=0;break;}
          if(ok) tmp2[cnt++]=p; }
        if(cnt==0){ dead[c]=1; c--; /* rescan this position */ continue; }
        if(cnt<bestn){ bestn=cnt; bestc=c; memcpy(bestpl,tmp2,sizeof(int)*cnt); nb=cnt; if(cnt==1) break; }
      }
      if(bestc<0) break;
      int pick=bestpl[rnd()%nb];
      for(int w=0;w<W;w++) occ[w]|=pl[pick][w];
      curlist[ncur++]=pick;
    }
    if(ncur>bestp){
      bestp=ncur; nbest=ncur; memcpy(bestlist,curlist,sizeof(int)*ncur);
      FILE*f=fopen(outpath,"w");
      for(int i=0;i<nbest;i++){
        int p=bestlist[i]; int first=1;
        for(int w=0;w<W;w++){ unsigned long long m=pl[p][w]; while(m){ int b=__builtin_ctzll(m); m&=m-1; int c=w*64+b;
          fprintf(f,"%s%d %d",first?"":" ",c/N,c%N); first=0; } }
        fprintf(f,"\n");
      }
      fclose(f);
      fprintf(stderr,"it %d new best %d (%.2fs)\n",it,bestp,(double)clock()/CLOCKS_PER_SEC-t0);
    }
  }
  fprintf(stderr,"final best %d\n",bestp);
  return 0;
}
