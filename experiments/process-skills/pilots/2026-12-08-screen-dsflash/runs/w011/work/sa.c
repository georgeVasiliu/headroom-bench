#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define R 31
#define K 16
#define NT 560

static int T[NT][3];          /* column triples */
static int tl[K][105];        /* triples containing column c */
static int M[R][K];
static int cnt[NT][27];
static int cov[NT];
static int score;

static unsigned long long rs;
static inline unsigned rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>11); }

static void build_tables(void){
    int t=0;
    for(int i=0;i<K;i++)for(int j=i+1;j<K;j++)for(int l=j+1;l<K;l++){
        T[t][0]=i;T[t][1]=j;T[t][2]=l;t++;
    }
    int idx[K]; memset(idx,0,sizeof(idx));
    for(int tt=0;tt<NT;tt++)for(int p=0;p<3;p++){
        int c=T[tt][p];
        tl[c][idx[c]++]=tt;
    }
}

static int full_score(void){
    int s=0;
    for(int i=0;i<K;i++)for(int j=i+1;j<K;j++)for(int l=j+1;l<K;l++){
        int seen[27]; memset(seen,0,sizeof(seen));
        for(int r=0;r<R;r++) seen[9*M[r][i]+3*M[r][j]+M[r][l]]=1;
        for(int q=0;q<27;q++) s+=seen[q];
    }
    return s;
}

static void rebuild(void){
    memset(cnt,0,sizeof(cnt));
    for(int t=0;t<NT;t++){
        int a=T[t][0],b=T[t][1],c=T[t][2];
        for(int r=0;r<R;r++) cnt[t][9*M[r][a]+3*M[r][b]+M[r][c]]++;
        int nc=0;
        for(int q=0;q<27;q++) if(cnt[t][q]) nc++;
        cov[t]=nc;
    }
    score=0; for(int t=0;t<NT;t++) score+=cov[t];
}

static inline int oldval(int t,int r,int c){
    int a=T[t][0],b=T[t][1],cc=T[t][2];
    return 9*M[r][a]+3*M[r][b]+M[r][cc];
}
static inline int newval(int t,int r,int c,int v){
    int a=T[t][0],b=T[t][1],cc=T[t][2];
    int x=(a==c)?v:M[r][a], y=(b==c)?v:M[r][b], z=(cc==c)?v:M[r][cc];
    return 9*x+3*y+z;
}

static void write_best(const char*path){
    FILE*f=fopen(path,"w");
    for(int r=0;r<R;r++){for(int c=0;c<K;c++) fprintf(f,c?" %d":"%d",M[r][c]); fprintf(f,"\n");}
    fclose(f);
}

int main(int argc,char**argv){
    unsigned long long seed = argc>1?strtoull(argv[1],0,10):12345;
    double secs = argc>2?atof(argv[2]):60.0;
    int L = argc>3?atoi(argv[3]):5000;
    rs = seed*2654435761ULL+1; if(!rs) rs=1;
    for(int i=0;i<50;i++) rnd();
    build_tables();
    /* init: random */
    for(int r=0;r<R;r++)for(int c=0;c<K;c++) M[r][c]=rnd()%3;
    rebuild();
    int best=score;
    int *hist=malloc(sizeof(int)*L);
    for(int i=0;i<L;i++) hist[i]=score;
    clock_t t0=clock();
    long long it=0;
    int hidx=0;
    while(1){
        if((it&4095)==0){
            double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
            if(el>secs) break;
        }
        it++;
        int r=rnd()%R, c=rnd()%K;
        int old=M[r][c], v=rnd()%3;
        if(v==old) continue;
        int delta=0;
        int *lst=tl[c];
        for(int k=0;k<105;k++){
            int t=lst[k];
            int ov=oldval(t,r,c), nv=newval(t,r,c,v);
            if(ov!=nv){
                if(cnt[t][nv]==0) delta++;
                if(cnt[t][ov]==1) delta--;
            }
        }
        int ns=score+delta;
        if(ns>=hist[hidx] || ns>=score){
            /* apply */
            for(int k=0;k<105;k++){
                int t=lst[k];
                int ov=oldval(t,r,c), nv=newval(t,r,c,v);
                if(ov!=nv){
                    cnt[t][ov]--; if(cnt[t][ov]==0) cov[t]--;
                    cnt[t][nv]++; if(cnt[t][nv]==1) cov[t]++;
                }
            }
            M[r][c]=v; score=ns;
            if(score>best){
                best=score; write_best("/work/best_M.txt");
                fprintf(stderr,"it=%lld best=%d (%.1fs)\n",it,best,(double)(clock()-t0)/CLOCKS_PER_SEC);
            }
        }
        hist[hidx]=score;
        hidx++; if(hidx==L) hidx=0;
    }
    fprintf(stderr,"final best=%d it=%lld\n",best,it);
    return 0;
}
