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

int pos[N], blocked[N], buf[N], h, len;
int bestlen=0, bestpath[N];

void clearall(void){ int i; for(i=0;i<N;i++){pos[i]=-1;blocked[i]=0;} h=0; len=0; }
void add_tail(int u){ int k; buf[(h+len)%N]=u; pos[u]=len; for(k=0;k<6;k++){int w=adj[u][k]; if(pos[w]<0)blocked[w]++;} len++; }
void add_head(int u){ int k; h=(h-1+N)%N; buf[h]=u; pos[u]=0; for(k=0;k<6;k++){int w=adj[u][k]; if(pos[w]<0)blocked[w]++;} len++; }
void rem_tail(void){ int k,u; len--; u=buf[(h+len)%N]; pos[u]=-1; for(k=0;k<6;k++){int w=adj[u][k]; if(pos[w]<0)blocked[w]--;} }
void rem_head(void){ int k,u; u=buf[h]; pos[u]=-1; h=(h+1)%N; len--; for(k=0;k<6;k++){int w=adj[u][k]; if(pos[w]<0)blocked[w]--;} }
static inline int onward(int u){ int k,c=0; for(k=0;k<6;k++){int w=adj[u][k]; if(pos[w]<0&&blocked[w]==0)c++;} return c; }
static inline int costf(int u){ int k,c=0; for(k=0;k<6;k++){int w=adj[u][k]; if(pos[w]<0&&blocked[w]==1)c++;} return c; }
static inline int alive_after(int u){ /* dead count proxy: free nbrs becoming dead */ return costf(u); }
int cands[8];
static inline int get_cands(int e){ int k,n=0; for(k=0;k<6;k++){int u=adj[e][k]; if(pos[u]<0&&blocked[u]==1)cands[n++]=u;} return n; }
void save_best(void){ int i; for(i=0;i<len;i++)bestpath[i]=buf[(h+i)%N]; bestlen=len; }
void writebest(const char*fn){ FILE*f=fopen(fn,"w"); int i; for(i=0;i<bestlen;i++){int id=bestpath[i]; int x=id/(NY*NZ), r=id%(NY*NZ), y=r/NZ, z=r%NZ; fprintf(f,"%d %d %d\n",x,y,z);} fclose(f); }

/* heuristic id: 0=min onward, 1=min cost, 2=max onward, 3=random */
static int gstep(int prob_rand,int endsel,int heur){
    int nt,nh,i,e,n; int tbuf[8],hbuf[8];
    nt=get_cands(buf[(h+len-1)%N]); memcpy(tbuf,cands,nt*sizeof(int));
    nh=get_cands(buf[h]); memcpy(hbuf,cands,nh*sizeof(int));
    if(nt==0&&nh==0) return 0;
    int useTail;
    if(nt==0)useTail=0; else if(nh==0)useTail=1;
    else if(endsel==0)useTail=1;
    else if(endsel==1)useTail=(nt<=nh);
    else if(endsel==2)useTail=(nt>=nh);
    else useTail=rnd()&1;
    int*c=useTail?tbuf:hbuf; n=useTail?nt:nh;
    int pick;
    if(n==1)pick=c[0];
    else if(rr(100)<prob_rand)pick=c[rr(n)];
    else{
        int (*fn)(int)= (heur==1)?costf:onward;
        int bv=fn(c[0]),cnt=0,ties[8],i2;
        if(heur==2){ for(i2=1;i2<n;i2++){int v=fn(c[i2]); if(v>bv)bv=v;} for(i2=0;i2<n;i2++) if(fn(c[i2])==bv)ties[cnt++]=c[i2]; }
        else { for(i2=1;i2<n;i2++){int v=fn(c[i2]); if(v<bv)bv=v;} for(i2=0;i2<n;i2++) if(fn(c[i2])==bv)ties[cnt++]=c[i2]; }
        pick=ties[rr(cnt)];
    }
    if(useTail)add_tail(pick); else add_head(pick);
    return 1;
}
void greedy(int pr,int es,int heur){ while(gstep(pr,es,heur)); }

int main(int argc,char**argv){
    int i,x,y,z,k;
    unsigned long long seed=(argc>1)?strtoull(argv[1],0,10):1;
    long long iters=(argc>2)?atoll(argv[2]):200000LL;
    int prob_rand=(argc>3)?atoi(argv[3]):20;
    int endsel=(argc>4)?atoi(argv[4]):0;
    int maxtrim=(argc>5)?atoi(argv[5]):40;
    int restartp=(argc>6)?atoi(argv[6]):25;
    int heur=(argc>7)?atoi(argv[7]):1;
    const char*out=(argc>8)?argv[8]:"best.txt";
    rs=seed*2862933555777941757ULL+3037000493ULL; if(!rs)rs=88172645463325252ULL;
    for(x=0;x<NX;x++)for(y=0;y<NY;y++)for(z=0;z<NZ;z++){int id=(x*NY+y)*NZ+z;k=0;
        adj[id][k++]=(((x+1)%NX)*NY+y)*NZ+z; adj[id][k++]=(((x+NX-1)%NX)*NY+y)*NZ+z;
        adj[id][k++]=(x*NY+(y+1)%NY)*NZ+z; adj[id][k++]=(x*NY+(y+NY-1)%NY)*NZ+z;
        adj[id][k++]=(x*NY+y)*NZ+(z+1)%NZ; adj[id][k++]=(x*NY+y)*NZ+(z+NZ-1)%NZ; }
    clearall(); add_tail(rr(N)); greedy(prob_rand,endsel,heur); save_best();
    for(long long it=0;it<iters;it++){
        if(rr(100)<restartp||bestlen<=2){ clearall(); add_tail(rr(N)); }
        else{ clearall(); for(i=0;i<bestlen;i++)add_tail(bestpath[i]);
            int k2=1+rr(maxtrim); if(k2>len-1)k2=len-1; int ft=rnd()&1;
            for(i=0;i<k2;i++){ if(len<=1)break; if(ft)rem_tail(); else rem_head(); } }
        greedy(prob_rand,endsel,heur);
        if(len>bestlen){ save_best(); writebest(out); fprintf(stderr,"it=%lld best=%d\n",it,bestlen); }
    }
    writebest(out); printf("BEST %d\n",bestlen); return 0;
}
