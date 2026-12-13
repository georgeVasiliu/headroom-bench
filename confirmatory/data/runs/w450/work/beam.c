#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#define N 504
#define W 8
static int IDX[7][8][9]; static int CX[N],CY[N],CZ[N];
static uint64_t NM[N][W]; static int NBL[N][6];
static inline int inS(const uint64_t*S,int v){return (S[v>>6]>>(v&63))&1;}
static inline void setbit(uint64_t*S,int v){S[v>>6]|=1ULL<<(v&63);}
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static uint64_t rngs=88172645463325252ULL;
static inline uint64_t rnd(){rngs^=rngs<<13;rngs^=rngs>>7;rngs^=rngs<<17;return rngs;}
static inline int rndn(int n){return (int)(rnd()% (uint64_t)n);}
static int cand(int v,const uint64_t*S,int*out){
  int c=0; uint64_t vb[W]={0}; vb[v>>6]=1ULL<<(v&63);
  for(int i=0;i<6;i++){int u=NBL[v][i]; if(inS(S,u))continue;
    int ok=1; for(int w=0;w<W;w++) if((NM[u][w]&S[w])!=vb[w]){ok=0;break;}
    if(ok)out[c++]=u;}
  return c;
}
static int bestlen=0,bestpath[N];
static void save(void){FILE*f=fopen("/work/best.txt","w");for(int i=0;i<bestlen;i++)fprintf(f,"%d %d %d\n",CX[bestpath[i]],CY[bestpath[i]],CZ[bestpath[i]]);fclose(f);}

#define MAXB 4000
typedef struct { int len; int path[N]; uint64_t S[W]; int score; } St;
static St *beam, *beam2;
static int heuristic=0;
static int score_state(St*st){
  int tail=st->path[st->len-1]; int buf[6];
  int c=cand(tail,st->S,buf);
  if(heuristic==0) return c*1000+rndn(999);
  if(heuristic==1){ /* count free vertices */
    int free_=0;
    for(int v=0;v<N;v++){ if(inS(st->S,v))continue; int k=0;
      for(int w=0;w<W;w++){uint64_t x=NM[v][w]&st->S[w]; k+=__builtin_popcountll(x); if(k>0)break;}
      if(k==0)free_++;}
    return free_*1000+rndn(999);
  }
  if(heuristic==2){ /* c + free */
    int free_=0;
    for(int v=0;v<N;v++){ if(inS(st->S,v))continue; int k=0;
      for(int w=0;w<W;w++){uint64_t x=NM[v][w]&st->S[w]; k+=__builtin_popcountll(x); if(k>0)break;}
      if(k==0)free_++;}
    return (free_*4+c)*100+rndn(99);
  }
  return c*1000+rndn(999);
}
int main(int argc,char**argv){
  double tl=argc>1?atof(argv[1]):10.0; int B=argc>2?atoi(argv[2]):500;
  heuristic=argc>3?atoi(argv[3]):0;
  if(argc>4) rngs=strtoull(argv[4],0,10)*2654435761ULL+12345;
  if(B>MAXB)B=MAXB;
  int n=0;
  for(int x=0;x<7;x++)for(int y=0;y<8;y++)for(int z=0;z<9;z++){IDX[x][y][z]=n;CX[n]=x;CY[n]=y;CZ[n]=z;n++;}
  for(int x=0;x<7;x++)for(int y=0;y<8;y++)for(int z=0;z<9;z++){
    int v=IDX[x][y][z],k=0;
    int nb[6][3]={{((x+1)%7),y,z},{((x+6)%7),y,z},{x,(y+1)%8,z},{x,(y+7)%8,z},{x,y,(z+1)%9},{x,y,(z+8)%9}};
    for(int i=0;i<6;i++){int u=IDX[nb[i][0]][nb[i][1]][nb[i][2]];NBL[v][k++]=u;NM[v][u>>6]|=1ULL<<(u&63);}
  }
  beam=malloc(sizeof(St)*MAXB); beam2=malloc(sizeof(St)*MAXB*6);
  double t0=now(),dead=t0+tl; int runs=0;
  while(now()<dead){
    runs++;
    int nb=0;
    int st=rndn(N);
    beam[0].len=1; beam[0].path[0]=st; memset(beam[0].S,0,sizeof(beam[0].S)); setbit(beam[0].S,st); nb=1;
    while(nb>0 && now()<dead){
      int n2=0;
      for(int i=0;i<nb;i++){
        St*s=&beam[i]; int buf[6];
        int c=cand(s->path[s->len-1],s->S,buf);
        if(c==0){
          /* try reversing */
          int rev=1;
          for(int a=0,b=s->len-1;a<b;a++,b--){int t=s->path[a];s->path[a]=s->path[b];s->path[b]=t;}
          c=cand(s->path[s->len-1],s->S,buf);
          if(c==0){
            if(s->len>bestlen){bestlen=s->len;memcpy(bestpath,s->path,s->len*sizeof(int));save();fprintf(stderr,"%d %.2f\n",bestlen,now()-t0);}
            continue;
          }
        }
        for(int j=0;j<c;j++){
          if(n2>=MAXB*6) break;
          St*d=&beam2[n2++];
          d->len=s->len+1; memcpy(d->path,s->path,s->len*sizeof(int)); memcpy(d->S,s->S,sizeof(s->S));
          d->path[s->len]=buf[j]; setbit(d->S,buf[j]);
        }
      }
      if(n2==0) break;
      for(int i=0;i<n2;i++) beam2[i].score=score_state(&beam2[i]);
      /* partial sort: select top B */
      if(n2>B){
        /* quickselect on score */
        int lo=0,hi=n2-1,target=B-1;
        while(lo<hi){
          int p=beam2[lo+(int)(rnd()%(hi-lo+1))].score;
          int i=lo,j=hi;
          while(i<=j){ while(beam2[i].score>p)i++; while(beam2[j].score<p)j--; if(i<=j){St t=beam2[i];beam2[i]=beam2[j];beam2[j]=t;i++;j--;} }
          if(target<=j)hi=j; else if(target>=i)lo=i; else break;
        }
        n2=B;
      }
      /* move to beam */
      memcpy(beam,beam2,sizeof(St)*n2); nb=n2;
    }
    if(nb>0){ /* final states in beam are also candidates */
      for(int i=0;i<nb;i++) if(beam[i].len>bestlen){bestlen=beam[i].len;memcpy(bestpath,beam[i].path,beam[i].len*sizeof(int));save();fprintf(stderr,"%d %.2f\n",bestlen,now()-t0);}
    }
  }
  printf("best %d runs %d\n",bestlen,runs);
  return 0;
}
