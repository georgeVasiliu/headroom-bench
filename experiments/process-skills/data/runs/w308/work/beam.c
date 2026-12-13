#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
static int adj[N][6];
static unsigned long long rs;
static inline unsigned rnd(void){ rs ^= rs<<13; rs ^= rs>>7; rs ^= rs<<17; return (unsigned)(rs>>32); }
static inline int rr(int n){ return (int)(rnd()%(unsigned)n); }

typedef struct {
    int m;
    short pos[N];
    unsigned char blk[N];
    int path[N];
    double score;
    unsigned long long hh;
} State;

static unsigned long long vhash[N];
static int bestlen=0, bestpath[N];
static State *nxt;

void writebest(const char*fn){ FILE*f=fopen(fn,"w"); int i; for(i=0;i<bestlen;i++){int id=bestpath[i]; int x=id/(NY*NZ), r=id%(NY*NZ), y=r/NZ, z=r%NZ; fprintf(f,"%d %d %d\n",x,y,z);} fclose(f); }

static double scoreState(State*s){
    int i, alive=0;
    for(i=0;i<N;i++) if(s->pos[i]<0 && s->blk[i]<=1) alive++;
    return (double)alive + (double)(rnd()%1000)*1e-4;
}
static int cmpIdx(const void*a,const void*b){
    int ia=*(const int*)a, ib=*(const int*)b;
    double d=nxt[ia].score-nxt[ib].score;
    if(d>0) return -1; if(d<0) return 1; return 0;
}
#define HB 22
static int *htab=NULL;
static unsigned long long *hkey=NULL;

int main(int argc,char**argv){
    int i,x,y,z,k;
    unsigned long long seed=(argc>1)?strtoull(argv[1],0,10):1;
    int B=(argc>2)?atoi(argv[2]):200;
    const char*out=(argc>3)?argv[3]:"beam.txt";
    rs=seed*2862933555777941757ULL+3037000493ULL; if(!rs)rs=88172645463325252ULL;
    for(x=0;x<NX;x++)for(y=0;y<NY;y++)for(z=0;z<NZ;z++){int id=(x*NY+y)*NZ+z;k=0;
        adj[id][k++]=(((x+1)%NX)*NY+y)*NZ+z; adj[id][k++]=(((x+NX-1)%NX)*NY+y)*NZ+z;
        adj[id][k++]=(x*NY+(y+1)%NY)*NZ+z; adj[id][k++]=(x*NY+(y+NY-1)%NY)*NZ+z;
        adj[id][k++]=(x*NY+y)*NZ+(z+1)%NZ; adj[id][k++]=(x*NY+y)*NZ+(z+NZ-1)%NZ; }
    for(i=0;i<N;i++) vhash[i]=rnd()*((unsigned long long)rnd()|1);
    int cap = B*14+64;
    State*cur=malloc(sizeof(State)*cap);
    nxt=malloc(sizeof(State)*cap);
    htab=malloc(sizeof(int)*(1<<HB));
    hkey=malloc(sizeof(unsigned long long)*(1<<HB));
    {
        State*s=&cur[0]; s->m=1; s->path[0]=rr(N);
        for(i=0;i<N;i++){s->pos[i]=-1;s->blk[i]=0;}
        s->pos[s->path[0]]=0;
        for(k=0;k<6;k++){int w=adj[s->path[0]][k]; if(s->pos[w]<0)s->blk[w]++;}
        s->score=0; s->hh=vhash[s->path[0]];
    }
    int curN=1;
    bestlen=1; bestpath[0]=cur[0].path[0];
    int *idxarr=malloc(sizeof(int)*cap);

    for(int level=1; level<N; level++){
        int nxtN=0;
        memset(htab,0xff,sizeof(int)*(1<<HB));
        for(int si=0; si<curN; si++){
            State*s=&cur[si];
            int m=s->m;
            int ends[2]={ s->path[0], s->path[m-1] };
            for(int e2=0;e2<2;e2++){
                if(e2==1 && ends[1]==ends[0]) continue;
                int e=ends[e2];
                for(k=0;k<6;k++){
                    int u=adj[e][k];
                    if(s->pos[u]>=0) continue;
                    if(s->blk[u]!=1) continue;
                    State*c=&nxt[nxtN];
                    c->m=m+1;
                    memcpy(c->pos,s->pos,sizeof(short)*N);
                    memcpy(c->blk,s->blk,sizeof(unsigned char)*N);
                    if(e2==0){ c->path[0]=u; memcpy(c->path+1,s->path,sizeof(int)*m); }
                    else { memcpy(c->path,s->path,sizeof(int)*m); c->path[m]=u; }
                    c->pos[u]=0;
                    for(k=0;k<6;k++){int w=adj[u][k]; if(c->pos[w]<0)c->blk[w]++;}
                    c->hh = s->hh ^ vhash[u];
                    unsigned idx=(unsigned)(c->hh>>40)&((1<<HB)-1);
                    int dup=0;
                    while(htab[idx]>=0){ if(hkey[idx]==c->hh){dup=1;break;} idx=(idx+1)&((1<<HB)-1); }
                    if(dup) continue;
                    htab[idx]=nxtN; hkey[idx]=c->hh;
                    c->score=scoreState(c);
                    nxtN++;
                }
            }
        }
        if(nxtN==0) break;
        if(nxt[0].m>bestlen){ bestlen=nxt[0].m; memcpy(bestpath,nxt[0].path,sizeof(int)*bestlen); writebest(out); }
        if(nxtN>B){
            for(i=0;i<nxtN;i++)idxarr[i]=i;
            qsort(idxarr,nxtN,sizeof(int),cmpIdx);
            static State *tmp=NULL; if(!tmp) tmp=malloc(sizeof(State)*cap);
            for(i=0;i<B;i++) tmp[i]=nxt[idxarr[i]];
            memcpy(nxt,tmp,sizeof(State)*B);
            nxtN=B;
        }
        State*t=cur; cur=nxt; nxt=t;
        curN=nxtN;
        if(cur[0].m>bestlen){ bestlen=cur[0].m; memcpy(bestpath,cur[0].path,sizeof(int)*bestlen); writebest(out); }
        if(level%10==0) fprintf(stderr,"level %d beam %d best %d\n",level,curN,bestlen);
    }
    writebest(out);
    printf("BEST %d\n",bestlen);
    return 0;
}
