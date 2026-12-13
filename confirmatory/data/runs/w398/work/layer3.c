#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define X 7
#define Y 8
#define M (X*Y)
#define Z 9
int adj2[M][4];
static inline int id2(int x,int y){return x*Y+y;}
unsigned char in2[M], blocked[M]; int ad2[M];
int p2[2*M+10]; int h2,t2;
int lbest[M], lbestlen;
long nodes, nodelimit; int aborted; double t0,timelimit;
unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long rnd(){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}
double now(){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return (t.tv_sec-t0)+1e-9*t.tv_nsec;}
void build2(){for(int x=0;x<X;x++)for(int y=0;y<Y;y++){int v=id2(x,y),k=0;adj2[v][k++]=id2((x+1)%X,y);adj2[v][k++]=id2((x+X-1)%X,y);adj2[v][k++]=id2(x,(y+1)%Y);adj2[v][k++]=id2(x,(y+Y-1)%Y);}}
void add2(int v){in2[v]=1;for(int k=0;k<4;k++)ad2[adj2[v][k]]++;}
void rem2(int v){in2[v]=0;for(int k=0;k<4;k++)ad2[adj2[v][k]]--;}
int onward2(int w){int c=0;for(int k=0;k<4;k++){int u=adj2[w][k];if(!in2[u]&&!blocked[u]&&ad2[u]==0)c++;}return c;}
void save_layer(int len){lbestlen=len;int p=h2;for(int i=0;i<len;i++)lbest[i]=p2[p++];}
void dfs2(int len){
  if(++nodes>nodelimit){aborted=1;return;}
  if(len>lbestlen)save_layer(len);
  if(aborted)return;
  int e=p2[t2]; int cand[4],con[4],cn=0;
  for(int k=0;k<4;k++){int w=adj2[e][k];if(!in2[w]&&!blocked[w]&&ad2[w]==1){cand[cn]=w;con[cn]=onward2(w);cn++;}}
  if(cn==0)return;
  for(int i=1;i<cn;i++){int c=cand[i],o=con[i];int j=i-1;while(j>=0&&con[j]>o){cand[j+1]=cand[j];con[j+1]=con[j];j--;}cand[j+1]=c;con[j+1]=o;}
  int i=0;while(i<cn){int j=i;while(j+1<cn&&con[j+1]==con[i])j++;for(int a=j;a>i;a--){int b=i+rnd()%(a-i+1);int t=cand[a];cand[a]=cand[b];cand[b]=t;}i=j+1;}
  for(int q=0;q<cn;q++){int w=cand[q];p2[++t2]=w;add2(w);dfs2(len+1);rem2(w);t2--;if(aborted)return;}
}
int gen(int start){
  memset(in2,0,M);memset(ad2,0,sizeof(ad2));
  h2=M;t2=M;p2[M]=start;add2(start);lbestlen=0;nodes=0;aborted=0;
  dfs2(1);return lbestlen;
}
int glbest[Z][M], gllen[Z], glbesttotal=0;
void savetotal(int nl){int tot=0;for(int i=0;i<nl;i++)tot+=gllen[i];if(tot>glbesttotal){glbesttotal=tot;FILE*f=fopen("/work/bestlay.txt","w");for(int i=0;i<nl;i++)for(int j=0;j<gllen[i];j++){int v=glbest[i][j];int x=v/Y,y=v%Y;fprintf(f,"%d %d %d\n",x,y,i);}fclose(f);}}
int main(int argc,char**argv){
  build2();timelimit=argc>1?atof(argv[1]):20.0;rngstate=(argc>2?strtoull(argv[2],0,10):1)*2654435761ULL+1;
  struct timespec tt;clock_gettime(CLOCK_MONOTONIC,&tt);t0=tt.tv_sec+1e-9*tt.tv_nsec;
  int nlayers=argc>3?atoi(argv[3]):8; nodelimit=argc>4?atol(argv[4]):500000;
  // read A_order
  int A[M],na=0;FILE*fa=fopen("/work/A_order.txt","r");int x,y;while(fscanf(fa,"%d %d",&x,&y)==2){A[na++]=id2(x,y);}fclose(fa);
  long tries=0;
  while(now()<timelimit){
    tries++;
    gllen[0]=na;memcpy(glbest[0],A,na*sizeof(int));
    int ok=1;
    for(int i=1;i<nlayers;i++){
      memset(blocked,0,M);
      for(int j=0;j<gllen[i-1];j++)blocked[glbest[i-1][j]]=1;
      int c=glbest[i-1][gllen[i-1]-1];blocked[c]=0;
      if(nlayers==9 && i==8){for(int j=0;j<gllen[0];j++)blocked[glbest[0][j]]=1; if(blocked[c]){ok=0;break;}}
      int LL=gen(c);
      if(LL<2){ok=0;break;}
      gllen[i]=LL;memcpy(glbest[i],lbest,LL*sizeof(int));
    }
    if(ok)savetotal(nlayers);
  }
  printf("besttotal=%d tries=%ld time=%.2f nlayers=%d\n",glbesttotal,tries,now(),nlayers);
  return 0;
}
