#include <stdio.h>
#include <string.h>
#define N 504
int nb[N][6]; unsigned long long adjm[N];
typedef struct { unsigned short A[700]; short pos[N]; unsigned char cnt[N]; short lo,hi; short p; unsigned h1,h2; } St;
static int stamp[N]; static int stampver=1;
static inline int epv(const St*s,int x){ return (x==s->A[s->lo]||x==s->A[s->hi]); }
static inline int pot_old(const St*s,int w){
  if(s->pos[w]>=0) return 0; int c=s->cnt[w]; if(c==0) return 1;
  if(c==1){for(int k=0;k<6;k++){int x=nb[w][k]; if(s->pos[x]>=0) return epv(s,x);}} return 0; }
static inline int pot_new(const St*s,int w,int u,int h){
  if(w==u) return 0; if(s->pos[w]>=0) return 0;
  int c=s->cnt[w]+(int)((adjm[u]>>w)&1ULL);
  if(c==0) return 1;
  if(c==1){for(int k=0;k<6;k++){int x=nb[w][k]; if(x==u) return 1; if(s->pos[x]>=0) return (x==h)?((s->lo==s->hi)?1:0):epv(s,x);}}
  return 0; }
int main(){
  for(int z=0;z<9;z++)for(int y=0;y<8;y++)for(int x=0;x<7;x++){int v=x+7*(y+8*z);
    nb[v][0]=((x+1)%7)+7*(y+8*z); nb[v][1]=((x+6)%7)+7*(y+8*z);
    nb[v][2]=x+7*(((y+1)%8)+8*z); nb[v][3]=x+7*(((y+7)%8)+8*z);
    nb[v][4]=x+7*(y+8*((z+1)%9)); nb[v][5]=x+7*(y+8*((z+8)%9));}
  for(int v=0;v<N;v++){adjm[v]=0;for(int k=0;k<6;k++)adjm[v]|=1ULL<<nb[v][k];}
  St s; memset(&s,0,sizeof s); for(int i=0;i<N;i++) s.pos[i]=-1;
  s.lo=350; s.hi=349; s.hi++; s.A[s.hi]=0; s.pos[0]=s.hi;
  for(int k=0;k<6;k++) s.cnt[nb[0][k]]++;
  s.p=N-1;
  int side=0,u=1; int h=s.A[s.hi];
  int aff[16];int na=0; stampver++;
  stamp[u]=stampver; aff[na++]=u;
  for(int k=0;k<6;k++){int w=nb[u][k]; if(stamp[w]!=stampver){stamp[w]=stampver;aff[na++]=w;}}
  for(int k=0;k<6;k++){int w=nb[h][k]; if(stamp[w]!=stampver){stamp[w]=stampver;aff[na++]=w;}}
  printf("na=%d\n",na);
  int oldp=0,newp=0;
  for(int i=0;i<na;i++){int o=pot_old(&s,aff[i]); int n=pot_new(&s,aff[i],u,h); oldp+=o;newp+=n;
    printf("w=%d old=%d new=%d\n",aff[i],o,n);}
  printf("oldp=%d newp=%d pn=%d\n",oldp,newp,s.p+newp-oldp);
  return 0;}
