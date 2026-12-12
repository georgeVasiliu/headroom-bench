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
static inline int rr(int n){ return (int)(rnd()% (unsigned)n); }

int pos[N];
int blocked[N];
int buf[N];
int h, len;

int bestlen=0; int bestpath[N];
int bpos[N], bblocked[N], bbuf[N], bh, blen;

void clearall(void){
    int i;
    for(i=0;i<N;i++){ pos[i]=-1; blocked[i]=0; }
    h=0; len=0;
}
void add_tail(int u){
    int k; buf[(h+len)%N]=u; pos[u]=len;
    for(k=0;k<6;k++){ int w=adj[u][k]; if(pos[w]<0) blocked[w]++; }
    len++;
}
void add_head(int u){
    int k; h=(h-1+N)%N; buf[h]=u; pos[u]=0;
    for(k=0;k<6;k++){ int w=adj[u][k]; if(pos[w]<0) blocked[w]++; }
    len++;
}
void rem_tail(void){
    int k,u; len--; u=buf[(h+len)%N]; pos[u]=-1;
    for(k=0;k<6;k++){ int w=adj[u][k]; if(pos[w]<0) blocked[w]--; }
}
void rem_head(void){
    int k,u; u=buf[h]; pos[u]=-1; h=(h+1)%N; len--;
    for(k=0;k<6;k++){ int w=adj[u][k]; if(pos[w]<0) blocked[w]--; }
}
static inline int onward(int u){
    int k,c=0; for(k=0;k<6;k++){ int w=adj[u][k]; if(pos[w]<0 && blocked[w]==0) c++; } return c;
}
int cands[8];
static inline int get_cands(int e){
    int k,n=0; for(k=0;k<6;k++){ int u=adj[e][k]; if(pos[u]<0 && blocked[u]==1) cands[n++]=u; } return n;
}
void save_best(void){
    int i; for(i=0;i<len;i++) bestpath[i]=buf[(h+i)%N]; bestlen=len;
}
void load_best(void){
    int i;
    clearall();
    for(i=0;i<blen;i++) add_tail(bestpath[i]);
}
void writebest(const char *fn){
    FILE *f=fopen(fn,"w"); int i;
    for(i=0;i<bestlen;i++){
        int id=bestpath[i];
        int x=id/(NY*NZ); int r=id%(NY*NZ); int y=r/NZ; int z=r%NZ;
        fprintf(f,"%d %d %d\n",x,y,z);
    }
    fclose(f);
}

/* one greedy step; returns 1 if extended. mode 0: min onward, tie random.
   endsel: 0 = prefer tail, 1 = prefer smaller candidate set, 2 = random end */
static int gstep(int prob_rand, int endsel){
    int nt, nh, i, e, n;
    int tbuf[8], hbuf[8];
    nt=get_cands(buf[(h+len-1)%N]);
    memcpy(tbuf,cands,nt*sizeof(int));
    nh=get_cands(buf[h]);
    memcpy(hbuf,cands,nh*sizeof(int));
    if(nt==0 && nh==0) return 0;
    int useTail;
    if(nt==0) useTail=0;
    else if(nh==0) useTail=1;
    else if(endsel==0) useTail=1;
    else if(endsel==1) useTail = (nt<=nh)?1:0;
    else useTail = rnd()&1;
    int *c = useTail? tbuf : hbuf; n = useTail? nt: nh;
    int pick;
    if(n==1) pick=c[0];
    else if(rr(100)<prob_rand) pick=c[rr(n)];
    else {
        int bv=onward(c[0]), cnt=0, ties[8];
        for(i=1;i<n;i++){ int v=onward(c[i]); if(v<bv) bv=v; }
        for(i=0;i<n;i++) if(onward(c[i])==bv) ties[cnt++]=c[i];
        pick=ties[rr(cnt)];
    }
    if(useTail) add_tail(pick); else add_head(pick);
    return 1;
}
void greedy(int prob_rand,int endsel){ while(gstep(prob_rand,endsel)); }

int main(int argc,char**argv){
    int i,x,y,z,k;
    unsigned long long seed = (argc>1)?strtoull(argv[1],0,10):12345ULL;
    long long iters = (argc>2)?atoll(argv[2]):1000000LL;
    int prob_rand = (argc>3)?atoi(argv[3]):30;
    int endsel = (argc>4)?atoi(argv[4]):0;
    int maxtrim = (argc>5)?atoi(argv[5]):40;
    int restartp = (argc>6)?atoi(argv[6]):25;
    const char *out = (argc>7)?argv[7]:"best.txt";
    rs = seed*2862933555777941757ULL+3037000493ULL; if(rs==0) rs=88172645463325252ULL;

    for(x=0;x<NX;x++)for(y=0;y<NY;y++)for(z=0;z<NZ;z++){
        int id=(x*NY+y)*NZ+z; k=0;
        adj[id][k++]=(((x+1)%NX)*NY+y)*NZ+z;
        adj[id][k++]=(((x+NX-1)%NX)*NY+y)*NZ+z;
        adj[id][k++]=(x*NY+(y+1)%NY)*NZ+z;
        adj[id][k++]=(x*NY+(y+NY-1)%NY)*NZ+z;
        adj[id][k++]=(x*NY+y)*NZ+(z+1)%NZ;
        adj[id][k++]=(x*NY+y)*NZ+(z+NZ-1)%NZ;
    }
    clearall(); add_tail(rr(N)); greedy(prob_rand,endsel); save_best();

    long long improvements=0;
    for(long long it=0; it<iters; it++){
        if(rr(100)<restartp || blen<=2){
            clearall(); add_tail(rr(N));
        } else {
            load_best();
            int k2 = 1 + rr(maxtrim);
            if(k2>blen-1) k2=blen-1;
            int fromtail = rnd()&1;
            /* sometimes trim both ends */
            int both = (rr(4)==0);
            for(i=0;i<k2;i++){ if(len<=1)break; if(fromtail) rem_tail(); else rem_head(); }
            if(both){ int k3=1+rr(k2); for(i=0;i<k3;i++){ if(len<=1)break; if(fromtail) rem_head(); else rem_tail(); } }
        }
        greedy(prob_rand,endsel);
        if(len>bestlen){ save_best(); improvements++; writebest(out);
            fprintf(stderr,"it=%lld best=%d\n",it,bestlen); }
    }
    writebest(out);
    printf("BEST %d improvements=%lld\n",bestlen,improvements);
    return 0;
}
