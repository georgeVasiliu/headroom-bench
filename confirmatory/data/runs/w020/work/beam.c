#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 504
#define W 8
int nb[N][6];
static inline int idx(int x,int y,int z){return x+7*y+56*z;}
void build(void){
  for(int z=0;z<9;z++)for(int y=0;y<8;y++)for(int x=0;x<7;x++){
    int v=idx(x,y,z),k=0;
    nb[v][k++]=idx((x+1)%7,y,z); nb[v][k++]=idx((x+6)%7,y,z);
    nb[v][k++]=idx(x,(y+1)%8,z); nb[v][k++]=idx(x,(y+7)%8,z);
    nb[v][k++]=idx(x,y,(z+1)%9); nb[v][k++]=idx(x,y,(z+8)%9);
  }
}
typedef struct { unsigned long long m[W]; unsigned short seq[520]; unsigned short len; unsigned short e0,e1; int score; } P;
static inline int inM(P*p,int v){return (p->m[v>>6]>>(v&63))&1;}
static inline void setM(P*p,int v){p->m[v>>6]|=1ULL<<(v&63);}
static inline int degin(P*p,int c){int d=0;for(int i=0;i<6;i++)d+=inM(p,nb[c][i]);return d;}
static inline int nfree(P*p,int v){int n=0;for(int i=0;i<6;i++){int c=nb[v][i]; if(!inM(p,c)&&degin(p,c)==1)n++;}return n;}
int B=4000; double W1=0.5;
P *cur,*nxt;
int ncur=0,nnxt=0; int capN;
int best=0; unsigned short bestseq[520];
unsigned long long rs=12345;
static inline unsigned long long xr(){unsigned long long x=rs;x^=x<<13;x^=x>>7;x^=x<<17;rs=x;return x;}
static int cmp(const void*a,const void*b){const P*x=a,*y=b; if(x->score!=y->score) return y->score-x->score; if(x->len!=y->len) return y->len-x->len; return 0;}
void savecsv(void){
  FILE*f=fopen("best_beam.txt","w");
  for(int i=0;i<best;i++){int v=bestseq[i];fprintf(f,"%d %d %d\n",v%7,(v/7)%8,v/56);}
  fclose(f);
}
int main(int argc,char**argv){
  if(argc>1)B=atoi(argv[1]); if(argc>2)W1=atof(argv[2]); if(argc>3)rs=atoll(argv[3]);
  build();
  capN=B*10+100;
  cur=malloc(sizeof(P)*capN); nxt=malloc(sizeof(P)*capN);
  clock_t t0=clock();
  /* level 1 */
  ncur=1; memset(&cur[0],0,sizeof(P)); int s0=idx(0,0,0);
  cur[0].seq[0]=s0; cur[0].len=1; cur[0].e0=cur[0].e1=s0; setM(&cur[0],s0); cur[0].score=0;
  for(int lev=1;lev<=N;lev++){
    if(ncur==0) break;
    if(cur[0].len>best){best=cur[0].len;memcpy(bestseq,cur[0].seq,best*2);savecsv();
      printf("lev %d best %d\n",lev,best);fflush(stdout);}
    nnxt=0;
    for(int i=0;i<ncur;i++){
      P*p=&cur[i];
      for(int end=0;end<2;end++){
        int v = end? p->e1 : p->e0;
        if(p->len==1&&end==1) continue;
        for(int k=0;k<6;k++){
          int c=nb[v][k]; if(inM(p,c)) continue; if(degin(p,c)!=1) continue;
          if(nnxt>=capN) break;
          P*q=&nxt[nnxt];
          memcpy(q->m,p->m,sizeof p->m);
          memcpy(q->seq,p->seq,p->len*2);
          q->len=p->len+1; setM(q,c);
          if(end){ q->seq[q->len-1]=c; q->e0=p->e0; q->e1=c; }
          else { memmove(q->seq+1,q->seq,p->len*2); q->seq[0]=c; q->e0=c; q->e1=p->e1; }
          int f=nfree(q,q->e0)+nfree(q,q->e1);
          q->score = (int)(1000*q->len + W1*1000*f) + (int)(xr()%3);
          nnxt++;
        }
      }
    }
    if(nnxt==0) break;
    qsort(nxt,nnxt,sizeof(P),cmp);
    /* dedupe by mask+ends, keep top B */
    int kept=0;
    for(int i=0;i<nnxt&&kept<B;i++){
      P*q=&nxt[i]; int dup=0;
      for(int j=0;j<kept;j++){ P*r=&nxt[j];
        if(r->e0==q->e0&&r->e1==q->e1&&!memcmp(r->m,q->m,sizeof q->m)){dup=1;break;} }
      if(!dup){ if(kept!=i) memcpy(&nxt[kept],q,sizeof(P)); kept++; }
    }
    ncur=kept; P*t=cur;cur=nxt;nxt=t;
  }
  printf("final best %d time %.1f\n",best,(double)(clock()-t0)/CLOCKS_PER_SEC);
  return 0;
}
