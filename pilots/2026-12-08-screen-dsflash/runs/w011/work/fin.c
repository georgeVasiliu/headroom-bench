#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define R 31
#define K 16
#define NT 560

static int T3[NT][3];
static int tl[K][105];
static int M[R][K];
static int BM[R][K];
static int cnt[NT][27];
static int cov[NT];
static int score, best;
static const char*outpath="/work/best_M.txt";

static unsigned long long rs;
static inline unsigned rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>11); }
static inline double rndd(void){ return (rnd()%1000000)/1000000.0; }

static void build_tables(void){
    int t=0;
    for(int i=0;i<K;i++)for(int j=i+1;j<K;j++)for(int l=j+1;l<K;l++){T3[t][0]=i;T3[t][1]=j;T3[t][2]=l;t++;}
    int idx[K]; memset(idx,0,sizeof(idx));
    for(int tt=0;tt<NT;tt++)for(int p=0;p<3;p++){int c=T3[tt][p];tl[c][idx[c]++]=tt;}
}
static void rebuild(void){
    memset(cnt,0,sizeof(cnt));
    for(int t=0;t<NT;t++){
        int a=T3[t][0],b=T3[t][1],c=T3[t][2];
        for(int r=0;r<R;r++) cnt[t][9*M[r][a]+3*M[r][b]+M[r][c]]++;
        int nc=0; for(int q=0;q<27;q++) if(cnt[t][q]) nc++;
        cov[t]=nc;
    }
    score=0; for(int t=0;t<NT;t++) score+=cov[t];
}
static inline int oldval(int t,int r){int a=T3[t][0],b=T3[t][1],c=T3[t][2];return 9*M[r][a]+3*M[r][b]+M[r][c];}
static inline int newval(int t,int r,int c,int v){
    int a=T3[t][0],b=T3[t][1],cc=T3[t][2];
    int x=(a==c)?v:M[r][a], y=(b==c)?v:M[r][b], z=(cc==c)?v:M[r][cc];
    return 9*x+3*y+z;
}
static void write_best(void){
    FILE*f=fopen(outpath,"w");
    for(int r=0;r<R;r++){for(int c=0;c<K;c++) fprintf(f,c?" %d":"%d",M[r][c]); fprintf(f,"\n");}
    fclose(f);
}
static inline int flip_delta(int r,int c,int v){
    int delta=0; int *lst=tl[c];
    for(int k=0;k<105;k++){
        int t=lst[k];
        int ov=oldval(t,r), nv=newval(t,r,c,v);
        if(ov!=nv){ if(cnt[t][nv]==0) delta++; if(cnt[t][ov]==1) delta--; }
    }
    return delta;
}
static inline void do_flip(int r,int c,int v,int delta){
    int *lst=tl[c];
    for(int k=0;k<105;k++){
        int t=lst[k];
        int ov=oldval(t,r), nv=newval(t,r,c,v);
        if(ov!=nv){ cnt[t][ov]--; if(cnt[t][ov]==0) cov[t]--; cnt[t][nv]++; if(cnt[t][nv]==1) cov[t]++; }
    }
    M[r][c]=v; score+=delta;
    if(score>best){ best=score; memcpy(BM,M,sizeof(M)); write_best(); fprintf(stderr,"best=%d\n",best); }
}
/* greedy construction: fill rows one by one choosing best of NC random candidates */
static void greedy_init(int NC){
    static int seen[NT][27];
    memset(seen,0,sizeof(seen));
    int cand[K];
    for(int r=0;r<R;r++){
        int bestgain=-1; int bestrow[K];
        for(int c0=0;c0<NC;c0++){
            for(int c=0;c<K;c++) cand[c]=(int)(rnd()%3);
            int g=0;
            for(int t=0;t<NT;t++){
                int v=9*cand[T3[t][0]]+3*cand[T3[t][1]]+cand[T3[t][2]];
                if(!seen[t][v]) g++;
            }
            if(g>bestgain){ bestgain=g; memcpy(bestrow,cand,sizeof(cand)); }
        }
        for(int c=0;c<K;c++) M[r][c]=bestrow[c];
        for(int t=0;t<NT;t++){
            int v=9*M[r][T3[t][0]]+3*M[r][T3[t][1]]+M[r][T3[t][2]];
            seen[t][v]=1;
        }
    }
}

int main(int argc,char**argv){
    unsigned long long seed = argc>1?strtoull(argv[1],0,10):12345;
    double secs = argc>2?atof(argv[2]):60.0;
    int ginit = argc>3?atoi(argv[3]):0;
    double T0 = argc>4?atof(argv[4]):0.6, T1 = argc>5?atof(argv[5]):0.04;
    int cyc = argc>6?atoi(argv[6]):4000000;
    rs = seed*2654435761ULL+1; if(!rs) rs=1;
    for(int i=0;i<50;i++) rnd();
    build_tables();
    if(ginit){ greedy_init(400); }
    else for(int r=0;r<R;r++)for(int c=0;c<K;c++) M[r][c]=(int)(rnd()%3);
    rebuild();
    best=score; memcpy(BM,M,sizeof(M)); write_best();
    fprintf(stderr,"init score=%d\n",score);
    clock_t t0=clock();
    long long it=0;
    double temp=T0;
    while(1){
        if((it&2047)==0){ double el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>secs) break; }
        it++;
        int r=(int)(rnd()%R), c=(int)(rnd()%K);
        int old=M[r][c], v=(int)(rnd()%3);
        if(v==old) continue;
        int delta=flip_delta(r,c,v);
        int acc = (delta>=0);
        if(!acc){ double p=exp((double)delta/temp); acc = (rndd()<p); }
        if(acc) do_flip(r,c,v,delta);
        if((it%cyc)==0){ temp=T0; }
        else if((it&1023)==0){ temp*=0.9995; if(temp<T1) temp=T1; }
    }
    fprintf(stderr,"final best=%d it=%lld\n",best,it);
    return 0;
}
