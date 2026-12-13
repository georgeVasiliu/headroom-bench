#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 47
#define NC (N*N)
#define MAXP 320
static int offs[8][7][6][2];
static int grid[NC];
static int pcell[MAXP][7];
static int pn;
static int bestGrid[NC]; static int bestScore=0;
static double tlimit=60.0; static clock_t t0;
static unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long xr(void){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs; }
static inline int rnd(int n){ return (int)(xr()%(unsigned long long)n); }
static void build(void){
  int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int seen[8][7][2]; int nseen=0; int cur[7][2]; memcpy(cur,P,sizeof P);
  for(int r=0;r<4;r++){
    for(int refl=0;refl<2;refl++){
      int tmp[7][2];
      for(int i=0;i<7;i++){ tmp[i][0]=refl?-cur[i][0]:cur[i][0]; tmp[i][1]=cur[i][1]; }
      int mx=1000,my=1000;
      for(int i=0;i<7;i++){ if(tmp[i][0]<mx)mx=tmp[i][0]; if(tmp[i][1]<my)my=tmp[i][1]; }
      for(int i=0;i<7;i++){ tmp[i][0]-=mx; tmp[i][1]-=my; }
      for(int a=0;a<7;a++)for(int b=a+1;b<7;b++) if(tmp[a][1]>tmp[b][1]||(tmp[a][1]==tmp[b][1]&&tmp[a][0]>tmp[b][0])){int u=tmp[a][0],v=tmp[a][1];tmp[a][0]=tmp[b][0];tmp[a][1]=tmp[b][1];tmp[b][0]=u;tmp[b][1]=v;}
      int dup=0;
      for(int s=0;s<nseen;s++){ int eq=1; for(int i=0;i<7;i++) if(seen[s][i][0]!=tmp[i][0]||seen[s][i][1]!=tmp[i][1]){eq=0;break;} if(eq){dup=1;break;} }
      if(!dup){ memcpy(seen[nseen],tmp,sizeof tmp); nseen++; }
    }
    int nc2[7][2];
    for(int i=0;i<7;i++){ nc2[i][0]=cur[i][1]; nc2[i][1]=-cur[i][0]; }
    memcpy(cur,nc2,sizeof cur);
  }
  for(int o=0;o<nseen;o++) for(int k=0;k<7;k++){
    int t=0;
    for(int j=0;j<7;j++) if(j!=k){ offs[o][k][t][0]=seen[o][j][0]-seen[o][k][0]; offs[o][k][t][1]=seen[o][j][1]-seen[o][k][1]; t++; }
  }
}
static void writeSol(const char*path,int*g){
  FILE*f=fopen(path,"w"); if(!f)return;
  static int seen[NC]; memset(seen,0,sizeof seen);
  for(int i=0;i<NC;i++){
    if(g[i]>0 && !seen[i]){
      int id=g[i]; int cl[7],m=0;
      for(int j=0;j<NC;j++) if(g[j]==id){ cl[m++]=j; seen[j]=1; }
      if(m!=7){ fclose(f); return; }
      for(int j=0;j<7;j++) fprintf(f,"%d %d ",cl[j]%N,cl[j]/N);
      fprintf(f,"\n");
    }
  }
  fclose(f);
}
static void updateBest(void){
  if(pn>bestScore){ bestScore=pn; memcpy(bestGrid,grid,sizeof grid); writeSol("/work/sol_c.txt",bestGrid);
    fprintf(stderr,"[t=%.1f] best=%d\n",(double)(clock()-t0)/CLOCKS_PER_SEC,bestScore); }
}
static inline int fits(int o,int k,int c,int*cl){
  int x=c%N,y=c/N; cl[0]=c;
  for(int j=0;j<6;j++){
    int xx=x+offs[o][k][j][0], yy=y+offs[o][k][j][1];
    if(xx<0||xx>=N||yy<0||yy>=N) return 0;
    int cc=yy*N+xx; if(grid[cc]!=0) return 0; cl[j+1]=cc;
  }
  return 1;
}
/* free-cell list */
static int fl[NC], fpos[NC], nf;
static inline void fadd(int c){ fpos[c]=nf; fl[nf++]=c; }
static inline void fdel(int c){ int k=fpos[c]; fl[k]=fl[nf-1]; fpos[fl[k]]=k; nf--; }
static int candCnt(int c){
  int x=c%N,y=c/N,cnt=0;
  for(int o=0;o<8;o++) for(int k=0;k<7;k++){
    int ok=1;
    for(int j=0;j<6;j++){
      int xx=x+offs[o][k][j][0], yy=y+offs[o][k][j][1];
      if(xx<0||xx>=N||yy<0||yy>=N){ok=0;break;}
      if(grid[yy*N+xx]!=0){ok=0;break;}
    }
    if(ok)cnt++;
  }
  return cnt;
}
/* most-constrained greedy fill of all currently free cells */
static int SAMPLE=10;
static void mcg(void){
  nf=0; for(int i=0;i<NC;i++) if(grid[i]==0) fadd(i);
  while(nf>0){
    int bestc=-1,bc=100000;
    int k=SAMPLE; if(k>nf) k=nf;
    for(int t=0;t<k;t++){
      int c=fl[rnd(nf)];
      int q=candCnt(c);
      if(q<bc){bc=q;bestc=c; if(q==0) break;}
    }
    int c=bestc;
    if(bc==0){ fdel(c); continue; }
    /* pick random valid placement */
    int o0=rnd(8),k0=rnd(7),o=o0,kk=k0,cl[7]; int done=0;
    do{
      if(fits(o,kk,c,cl)){
        int slot=pn;
        for(int j=0;j<7;j++){ grid[cl[j]]=slot+1; pcell[slot][j]=cl[j]; if(fpos[cl[j]]<nf && fl[fpos[cl[j]]]==cl[j]) fdel(cl[j]); }
        pn++; done=1; break;
      }
      kk++; if(kk==7){kk=0;o=(o+1)&7;}
    }while(!(o==o0&&kk==k0));
    if(!done) fdel(c);
  }
}
int main(int argc,char**argv){
  t0=clock();
  tlimit=argc>1?atof(argv[1]):30.0;
  if(argc>2) rngs=strtoull(argv[2],0,10);
  if(argc>3) SAMPLE=atoi(argv[3]);
  build();
  long it=0;
  while(1){
    if((it&15)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tlimit) break;
    it++;
    memset(grid,0,sizeof grid); pn=0;
    mcg();
    updateBest();
  }
  fprintf(stderr,"done best=%d iters=%ld\n",bestScore,it);
  writeSol("/work/sol_c.txt",bestGrid);
  return 0;
}
