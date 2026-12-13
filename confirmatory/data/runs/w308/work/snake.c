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

int pos[N];
int blocked[N];
int buf[N];
int h, len;
int bestlen=0; int bestpath[N];

static inline int tailidx(void){ return (h+len-1)%N; }

void clearall(void){
    int i;
    for(i=0;i<N;i++){ pos[i]=-1; blocked[i]=0; }
    h=0; len=0;
}

void add_tail(int u){
    int k;
    buf[(h+len)%N]=u;
    pos[u]=len;
    for(k=0;k<6;k++){ int w=adj[u][k]; if(pos[w]<0) blocked[w]++; }
    len++;
}
void add_head(int u){
    int k;
    h=(h-1+N)%N;
    buf[h]=u;
    pos[u]=0;
    for(k=0;k<6;k++){ int w=adj[u][k]; if(pos[w]<0) blocked[w]++; }
    len++;
}
void rem_tail(void){
    int k,u;
    len--;
    u=buf[(h+len)%N];
    pos[u]=-1;
    for(k=0;k<6;k++){ int w=adj[u][k]; if(pos[w]<0) blocked[w]--; }
}
void rem_head(void){
    int k,u;
    u=buf[h];
    pos[u]=-1;
    h=(h+1)%N;
    len--;
    for(k=0;k<6;k++){ int w=adj[u][k]; if(pos[w]<0) blocked[w]--; }
}

/* onward count for candidate u */
static inline int onward(int u){
    int k,c=0;
    for(k=0;k<6;k++){ int w=adj[u][k]; if(pos[w]<0 && blocked[w]==0) c++; }
    return c;
}

int cands[6];

/* returns number of candidates; fills cands */
static inline int get_cands(int e){
    int k,n=0;
    for(k=0;k<6;k++){ int u=adj[e][k]; if(pos[u]<0 && blocked[u]==1) cands[n++]=u; }
    return n;
}

void save_best(void){
    int i;
    for(i=0;i<len;i++) bestpath[i]=buf[(h+i)%N];
    bestlen=len;
}

/* greedy extension with randomness. rmode: 0 = min-onward, 1 = random among all, 2 = mix */
void greedy(int rmode, int prob_rand){
    for(;;){
        int e,n,ch,bi,bv,i;
        int did=0;
        /* try tail */
        e=buf[tailidx()];
        n=get_cands(e);
        if(n>0){
            if(n==1){ add_tail(cands[0]); }
            else {
                if((int)(rnd()%100) < prob_rand){ add_tail(cands[rnd()%n]); }
                else if(rmode==0){
                    bi=0; bv=onward(cands[0]);
                    for(i=1;i<n;i++){ int v=onward(cands[i]); if(v<bv){bv=v;bi=i;} }
                    /* random tie-break */
                    int cnt=0; int ties[6];
                    for(i=0;i<n;i++) if(onward(cands[i])==bv) ties[cnt++]=cands[i];
                    add_tail(ties[rnd()%cnt]);
                } else { add_tail(cands[rnd()%n]); }
            }
            did=1;
        }
        if(!did){
            e=buf[h];
            n=get_cands(e);
            if(n>0){
                if(n==1){ add_head(cands[0]); }
                else {
                    if((int)(rnd()%100) < prob_rand){ add_head(cands[rnd()%n]); }
                    else if(rmode==0){
                        int bv=onward(cands[0]); int cnt=0; int ties[6];
                        for(i=0;i<n;i++){ int v=onward(cands[i]); if(v<bv)bv=v; }
                        for(i=0;i<n;i++) if(onward(cands[i])==bv) ties[cnt++]=cands[i];
                        add_head(ties[rnd()%cnt]);
                    } else add_head(cands[rnd()%n]);
                }
                did=1;
            }
        }
        if(!did) break;
    }
}

void writebest(const char *fn){
    FILE *f=fopen(fn,"w");
    int i;
    for(i=0;i<bestlen;i++){
        int id=bestpath[i];
        int x=id/(NY*NZ); int r=id%(NY*NZ); int y=r/NZ; int z=r%NZ;
        fprintf(f,"%d %d %d\n",x,y,z);
    }
    fclose(f);
}

int main(int argc,char**argv){
    int i,x,y,z,k;
    unsigned long long seed = (argc>1)?strtoull(argv[1],0,10):12345ULL;
    long long iters = (argc>2)?atoll(argv[2]):1000000LL;
    int prob_rand = (argc>3)?atoi(argv[3]):20;
    const char *out = (argc>4)?argv[4]:"best.txt";
    rs = seed*2862933555777941757ULL+3037000493ULL;
    if(rs==0) rs=88172645463325252ULL;

    /* build adjacency */
    for(x=0;x<NX;x++)for(y=0;y<NY;y++)for(z=0;z<NZ;z++){
        int id=(x*NY+y)*NZ+z; k=0;
        adj[id][k++]=(((x+1)%NX)*NY+y)*NZ+z;
        adj[id][k++]=(((x+NX-1)%NX)*NY+y)*NZ+z;
        adj[id][k++]=(x*NY+(y+1)%NY)*NZ+z;
        adj[id][k++]=(x*NY+(y+NY-1)%NY)*NZ+z;
        adj[id][k++]=(x*NY+y)*NZ+(z+1)%NZ;
        adj[id][k++]=(x*NY+y)*NZ+(z+NZ-1)%NZ;
    }

    for(long long it=0; it<iters; it++){
        if(len==0 || (rnd()%1000)<300){
            clearall();
            add_tail(rnd()%N);
        } else {
            /* trim random amount from random end */
            int k2 = 1 + (int)(rnd()% 40);
            if(k2>len-1) k2=len-1;
            int fromtail = rnd()&1;
            for(i=0;i<k2;i++){ if(len<=1)break; if(fromtail) rem_tail(); else rem_head(); }
            if(len==0){ clearall(); add_tail(rnd()%N); }
        }
        greedy(0, prob_rand);
        if(len>bestlen){ save_best(); if(bestlen%1==0){ writebest(out); fprintf(stderr,"it=%lld best=%d\n",it,bestlen);} }
    }
    writebest(out);
    printf("BEST %d\n",bestlen);
    return 0;
}
