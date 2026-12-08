#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define R 31
#define K 16
#define NT 560

static int T[NT][3];
static int tl[K][105];
static int M[R][K];
static int cnt[NT][27];
static int cov[NT];
static int score;
static int best;
static const char*outpath="/work/best_M.txt";

static unsigned long long rs;
static inline unsigned rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>11); }

static void build_tables(void){
    int t=0;
    for(int i=0;i<K;i++)for(int j=i+1;j<K;j++)for(int l=j+1;l<K;l++){T[t][0]=i;T[t][1]=j;T[t][2]=l;t++;}
    int idx[K]; memset(idx,0,sizeof(idx));
    for(int tt=0;tt<NT;tt++)for(int p=0;p<3;p++){int c=T[tt][p];tl[c][idx[c]++]=tt;}
}
static void rebuild(void){
    memset(cnt,0,sizeof(cnt));
    for(int t=0;t<NT;t++){
        int a=T[t][0],b=T[t][1],c=T[t][2];
        for(int r=0;r<R;r++) cnt[t][9*M[r][a]+3*M[r][b]+M[r][c]]++;
        int nc=0; for(int q=0;q<27;q++) if(cnt[t][q]) nc++;
        cov[t]=nc;
    }
    score=0; for(int t=0;t<NT;t++) score+=cov[t];
}
static inline int oldval(int t,int r){int a=T[t][0],b=T[t][1],c=T[t][2];return 9*M[r][a]+3*M[r][b]+M[r][c];}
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
/* flip and return delta (applied) */
static inline int apply_flip(int r,int c,int v){
    int old=M[r][c], delta=0; int *lst=tl[c];
    for(int k=0;k<105;k++){
        int t=lst[k];
        int ov=oldval(t,r), nv=newval(t,r,c,v);
        if(ov!=nv){ cnt[t][ov]--; if(cnt[t][ov]==0) cov[t]--; cnt[t][nv]++; if(cnt[t][nv]==1) cov[t]++; }
    }
    /* recompute delta from cov change: use score change */
    (void)delta;
    int s2=0; for(int k=0;k<105;k++){}
    M[r][c]=v;
    return 0;
}
static inline int flip_delta(int r,int c,int v){
    int old=M[r][c], delta=0; int *lst=tl[c];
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
    if(score>best){ best=score; write_best(outpath);
        fprintf(stderr,"  best=%d\n",best); }
}

int main(int argc,char**argv){
    unsigned long long seed = argc>1?strtoull(argv[1],0,10):12345;
    double secs = argc>2?atof(argv[2]):60.0;
    int L = argc>3?atoi(argv[3]):50000;
    int foc = argc>4?atoi(argv[4]):0; /* percentage of focused moves */
    rs = seed*2654435761ULL+1; if(!rs) rs=1;
    for(int i=0;i<50;i++) rnd();
    build_tables();
    for(int r=0;r<R;r++)for(int c=0;c<K;c++) M[r][c]=rnd()%3;
    rebuild();
    best=score; write_best(outpath);
    int *hist=malloc(sizeof(int)*L);
    for(int i=0;i<L;i++) hist[i]=score;
    clock_t t0=clock();
    long long it=0; int hidx=0;
    long long lastImp=0;
    while(1){
        if((it&2047)==0){ double el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>secs) break;
            if(it-lastImp > 8000000LL){ /* restart from best file content: re-randomize some cells */
            }
        }
        it++;
        int typ = (int)(rnd()%100);
        if(typ < (unsigned)foc){
            /* focused move: cover a specific uncovered pattern */
            int t=-1,p=-1;
            for(int tr=0;tr<30;tr++){ int q=rnd()%NT; if(cov[q]<27){ t=q; 
                int base=(int)(rnd()%27); int found=-1;
                for(int z=0;z<27;z++){ int pp=(base+z)%27; if(cnt[t][pp]==0){found=pp;break;} }
                if(found>=0){ p=found; break; } t=-1; } }
            if(t<0) continue;
            int a=p/9,b=(p/3)%3,cc=p%3;
            int cols[3]={T[t][0],T[t][1],T[t][2]}; int vals[3]={a,b,cc};
            int r=(int)(rnd()%R);
            int tot=0, nf=0; int fc[3],fv[3],fo[3];
            for(int i=0;i<3;i++){ if(M[r][cols[i]]!=vals[i]){ int d=flip_delta(r,cols[i],vals[i]); do_flip(r,cols[i],vals[i],d); tot+=d; fc[nf]=cols[i];fo[nf]=M[r][cols[i]]; fv[nf]=vals[i]; nf++; } }
            if(score < hist[hidx]){ /* undo */
                for(int i=nf-1;i>=0;i--){ /* restore old value */
                    int oc=M[r][fc[i]]; int ovold = (i<3? 0:0);
                    (void)oc; (void)ovold;
                }
                /* redo: we stored old as fo but after do_flip M changed; need old values saved before */
            }
            hist[hidx]=score; hidx++; if(hidx==L) hidx=0;
            if(score>lastImp) lastImp=it;
        } else {
            int r=rnd()%R, c=rnd()%K;
            int old=M[r][c], v=rnd()%3;
            if(v==old) continue;
            int delta=flip_delta(r,c,v);
            int ns=score+delta;
            if(ns>=hist[hidx] || ns>=score){ do_flip(r,c,v,delta); }
            hist[hidx]=score; hidx++; if(hidx==L) hidx=0;
        }
    }
    fprintf(stderr,"final best=%d it=%lld\n",best,it);
    return 0;
}
