#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
#define CAP (2*N+10)
int nb[N][6];
int pos[N], cnt[N];
int buf[CAP]; int L,R,len;
int best[N], bestlen=0;
unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xr(){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}
static inline int rnd(int n){return (int)(xr()%(unsigned)n);}
static inline int idx(int x,int y,int z){return (x*NY+y)*NZ+z;}
static inline void coords(int v,int*c){int z=v%NZ;int t=v/NZ;int y=t%NY;int x=t/NY;c[0]=x;c[1]=y;c[2]=z;}
void addback(int w){pos[w]=R;buf[R++]=w;for(int i=0;i<6;i++)cnt[nb[w][i]]++;len++;}
void addfront(int w){pos[w]=L-1;buf[--L]=w;for(int i=0;i<6;i++)cnt[nb[w][i]]++;len++;}
void remback(){int w=buf[--R];pos[w]=-1;for(int i=0;i<6;i++)cnt[nb[w][i]]--;len--;}
void remfront(){int w=buf[L++];pos[w]=-1;for(int i=0;i<6;i++)cnt[nb[w][i]]--;len--;}
void reset(){len=0;L=N+5;R=L;memset(pos,-1,sizeof(pos));memset(cnt,0,sizeof(cnt));}
void savebest(){if(len>bestlen){bestlen=len;memcpy(best,buf+L,sizeof(int)*len);FILE*f=fopen("/work/best_dfs.txt","w");for(int i=0;i<len;i++){int c[3];coords(buf[L+i],c);fprintf(f,"%d %d %d\n",c[0],c[1],c[2]);}fclose(f);fprintf(stderr,"dfs best %d\n",bestlen);}}
int candidates(int e,int*out){int k=0;for(int i=0;i<6;i++){int w=nb[e][i];if(pos[w]<0&&cnt[w]==1)out[k++]=w;}return k;}
long long nodes=0, limit=0;
void dfs(){
  if(++nodes>limit) return;
  if(len>bestlen) savebest();
  if(len>=N) return;
  int e0=buf[L], e1=buf[R-1];
  int c0[6],c1[6];
  int k0=candidates(e0,c0), k1=candidates(e1,c1);
  if(k0==0&&k1==0) return;
  // Build combined candidate list with end flag, ordered by lookahead (min options first) with random tie
  int cand[12], endf[12], kk=0;
  for(int i=0;i<k0;i++){cand[kk]=c0[i];endf[kk]=0;kk++;}
  for(int i=0;i<k1;i++){cand[kk]=c1[i];endf[kk]=1;kk++;}
  // shuffle
  for(int i=kk-1;i>0;i--){int j=rnd(i+1);int t=cand[i];cand[i]=cand[j];cand[j]=t;t=endf[i];endf[i]=endf[j];endf[j]=t;}
  // sort by lookahead asc (insertion sort)
  int sc[12];
  for(int i=0;i<kk;i++){int w=cand[i];pos[w]=R;int s=0;for(int t=0;t<6;t++){int u=nb[w][t];if(pos[u]<0&&cnt[u]==1)s++;}pos[w]=-1;sc[i]=s;}
  for(int i=1;i<kk;i++){int cs=sc[i],cc=cand[i],ce=endf[i];int j=i-1;while(j>=0&&sc[j]>cs){sc[j+1]=sc[j];cand[j+1]=cand[j];endf[j+1]=endf[j];j--;}sc[j+1]=cs;cand[j+1]=cc;endf[j+1]=ce;}
  for(int i=0;i<kk;i++){
    if(nodes>limit) return;
    int w=cand[i];
    if(endf[i]) addback(w); else addfront(w);
    dfs();
    if(endf[i]) remback(); else remfront();
  }
}
int main(int argc,char**argv){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=idx(x,y,z),k=0;
    nb[v][k++]=idx((x+1)%NX,y,z);nb[v][k++]=idx((x+NX-1)%NX,y,z);
    nb[v][k++]=idx(x,(y+1)%NY,z);nb[v][k++]=idx(x,(y+NY-1)%NY,z);
    nb[v][k++]=idx(x,y,(z+1)%NZ);nb[v][k++]=idx(x,y,(z+NZ-1)%NZ);
  }
  double secs=argc>1?atof(argv[1]):20.0;
  limit=argc>2?atoll(argv[2]):1000000;
  rngstate^=(unsigned long long)time(NULL)*1000003ULL;
  clock_t t0=clock();
  long long runs=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<secs){
    runs++;
    reset();addback(rnd(N));
    nodes=0;
    dfs();
  }
  fprintf(stderr,"runs %lld best %d\n",runs,bestlen);
  return 0;
}
