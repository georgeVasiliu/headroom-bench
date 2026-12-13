#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 504
#define MAXL 340
unsigned char adjmat[N][(N+7)/8];
int nb[N][6];
unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }

int path[MAXL]; int pos[N]; unsigned char cnt[N];
int bestlen=0, bestpath[MAXL];
static void save_best(void){
  FILE*f=fopen("best.txt","w");
  for(int i=0;i<bestlen;i++){int v=bestpath[i];fprintf(f,"%d %d %d\n",v%7,(v/7)%8,v/56);}
  fclose(f);
}
/* dive from scratch at vertex s; mode: 0 random,1 warnsdorff min,2 max */
static int dive(int s,int mode){
  for(int i=0;i<N;i++){pos[i]=-1;cnt[i]=0;}
  int L=0; path[L]=s; pos[s]=L; L++;
  for(int k=0;k<6;k++) cnt[nb[s][k]]++;
  for(;;){
    int c2[12]; int nc=0;
    for(int side=0;side<2;side++){
      int h = side? path[0] : path[L-1];
      for(int k=0;k<6;k++){ int u=nb[h][k]; if(pos[u]>=0) continue; if(cnt[u]!=1) continue; c2[nc++]=u; }
    }
    if(nc==0) break;
    int u;
    if(mode==0){ u=c2[(int)(rnd()%(unsigned)nc)]; }
    else {
      int bo=-1, bc=-1; int cand[12]; int nk=0;
      for(int i=0;i<nc;i++){
        int w=c2[i]; int on=0;
        for(int k=0;k<6;k++){ int z=nb[w][k]; if(pos[z]<0 && cnt[z]==0) on++; }
        if(mode==1){ if(bc<0||on<bc){bc=on;nk=0;cand[nk++]=w;} else if(on==bc) cand[nk++]=w; }
        else { if(bc<0||on>bc){bc=on;nk=0;cand[nk++]=w;} else if(on==bc) cand[nk++]=w; }
      }
      u=cand[(int)(rnd()%(unsigned)nk)];
    }
    /* extend: prefer appending at the tail if u adjacent to tail else head */
    if(L>1 && (int)((adjmat[u][path[L-1]>>3]>>(path[L-1]&7))&1)){ path[L]=u; pos[u]=L; L++; }
    else { memmove(path+1,path,L*sizeof(int)); path[0]=u; for(int i=0;i<L;i++) pos[path[i]]=i; pos[u]=0; L++; }
    for(int k=0;k<6;k++) cnt[nb[u][k]]++;
  }
  return L;
}
int main(int argc,char**argv){
  int mode = argc>1? atoi(argv[1]):0;
  double tlim = argc>2? atof(argv[2]):5.0;
  if(argc>3) rs ^= (unsigned long long)atoll(argv[3])*0x9E3779B97F4A7C15ULL+7;
  for(int z=0;z<9;z++)for(int y=0;y<8;y++)for(int x=0;x<7;x++){int v=x+7*(y+8*z);
    nb[v][0]=((x+1)%7)+7*(y+8*z); nb[v][1]=((x+6)%7)+7*(y+8*z);
    nb[v][2]=x+7*(((y+1)%8)+8*z); nb[v][3]=x+7*(((y+7)%8)+8*z);
    nb[v][4]=x+7*(y+8*((z+1)%9)); nb[v][5]=x+7*(y+8*((z+8)%9));}
  memset(adjmat,0,sizeof adjmat);
  for(int v=0;v<N;v++)for(int k=0;k<6;k++) adjmat[v][nb[v][k]>>3]|=1<<(nb[v][k]&7);
  clock_t st=clock(); long long it=0; long long sum=0; int mx=0;
  while(1){
    if((it&255)==0 && (double)(clock()-st)/CLOCKS_PER_SEC>tlim) break;
    int L=dive((int)(rnd()%(unsigned)N),mode); it++; sum+=L;
    if(L>mx){mx=L; if(L>bestlen){bestlen=L; memcpy(bestpath,path,L*sizeof(int)); save_best();} }
  }
  printf("mode=%d iters=%lld mean=%.1f max=%d best=%d\n",mode,it,(double)sum/it,mx,bestlen);
  return 0;
}
