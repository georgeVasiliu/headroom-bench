#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define N 20
static int A[N][N];
static int bestA[N][N];
static int bestscore=-1;
static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int m){ return (int)(rnd()%(unsigned long long)m); }

static inline int c2pair(int r1,int r2){
    int pos[N], s2[N];
    for(int c=0;c<N;c++) pos[A[r1][c]]=c;
    for(int x=0;x<N;x++) s2[x]=A[r2][pos[x]];
    int cnt=0;
    for(int x=0;x<N;x++) if(s2[x]!=x && s2[s2[x]]==x) cnt++;
    return cnt>>1;
}
static int scoreall(void){
    int s=0;
    for(int i=0;i<N;i++) for(int j=i+1;j<N;j++) s+=c2pair(i,j);
    return s;
}
static void transpose(void){
    int t;
    for(int i=0;i<N;i++) for(int j=i+1;j<N;j++){ t=A[i][j]; A[i][j]=A[j][i]; A[j][i]=t; }
}
static void savebest(int sc){
    if(sc>bestscore){ bestscore=sc; memcpy(bestA,A,sizeof(A)); }
}
static void writefile(const char*path,int (*S)[N]){
    FILE*f=fopen(path,"w");
    for(int i=0;i<N;i++){ for(int j=0;j<N;j++){ fprintf(f,"%d%c",S[i][j], j==N-1?'\n':' '); } }
    fclose(f);
}
static int readfile(const char*path,int (*S)[N]){
    FILE*f=fopen(path,"r"); if(!f) return 0;
    for(int i=0;i<N;i++)for(int j=0;j<N;j++) if(fscanf(f,"%d",&S[i][j])!=1){fclose(f);return 0;}
    fclose(f); return 1;
}

/* row move: rows r1,r2 ; cycle of sigma=pi_r2 o pi_r1^-1 ; rotate values on cycle cols */
static int trymove(void){
    int r1=rndi(N), r2=rndi(N);
    if(r1==r2) return 0;
    int pos[N], s2[N];
    for(int c=0;c<N;c++) pos[A[r1][c]]=c;
    for(int x=0;x<N;x++) s2[x]=A[r2][pos[x]];
    int x0=rndi(N);
    int cols[N], k=0, x=x0;
    do { cols[k++]=pos[x]; x=s2[x]; } while(x!=x0 && k<N);
    if(k<2) return 0;
    int t=1+rndi(k-1);
    /* affected pairs old sum */
    int old=0;
    for(int r=0;r<N;r++){ if(r==r1||r==r2) continue; old+=c2pair(r1,r)+c2pair(r2,r); }
    old+=c2pair(r1,r2);
    /* apply rotation by t on the cycle */
    int va[N], vb[N];
    for(int i=0;i<k;i++){ va[i]=A[r1][cols[i]]; vb[i]=A[r2][cols[i]]; }
    for(int i=0;i<k;i++){
        int j=(i+t)%k;
        A[r1][cols[i]]=va[j]; A[r2][cols[i]]=vb[j];
    }
    int nw=0;
    for(int r=0;r<N;r++){ if(r==r1||r==r2) continue; nw+=c2pair(r1,r)+c2pair(r2,r); }
    nw+=c2pair(r1,r2);
    return nw-old;
}
/* undo-able version: we need to apply or revert. store last move */
static int lastr1,lastr2,lastcols[N],lastk,lastt;
static void applymove(int *delta){
    int r1=rndi(N), r2=rndi(N);
    if(r1==r2){ *delta=-1000000; lastk=0; return; }
    int pos[N], s2[N];
    for(int c=0;c<N;c++) pos[A[r1][c]]=c;
    for(int x=0;x<N;x++) s2[x]=A[r2][pos[x]];
    int x0=rndi(N);
    int cols[N], k=0, x=x0;
    do { cols[k++]=pos[x]; x=s2[x]; } while(x!=x0 && k<N);
    if(k<2){ *delta=-1000000; lastk=0; return; }
    int t=1+rndi(k-1);
    int old=0;
    for(int r=0;r<N;r++){ if(r==r1||r==r2) continue; old+=c2pair(r1,r)+c2pair(r2,r); }
    old+=c2pair(r1,r2);
    int va[N], vb[N];
    for(int i=0;i<k;i++){ va[i]=A[r1][cols[i]]; vb[i]=A[r2][cols[i]]; }
    for(int i=0;i<k;i++){ int j=(i+t)%k; A[r1][cols[i]]=va[j]; A[r2][cols[i]]=vb[j]; }
    int nw=0;
    for(int r=0;r<N;r++){ if(r==r1||r==r2) continue; nw+=c2pair(r1,r)+c2pair(r2,r); }
    nw+=c2pair(r1,r2);
    lastr1=r1;lastr2=r2;lastk=k;lastt=t;
    for(int i=0;i<k;i++) lastcols[i]=cols[i];
    *delta=nw-old;
}
static void undomove(void){
    if(lastk<2) return;
    int k=lastk,t=lastt;
    int va[N], vb[N];
    for(int i=0;i<k;i++){ va[i]=A[lastr1][lastcols[i]]; vb[i]=A[lastr2][lastcols[i]]; }
    /* inverse rotation: value at i came from (i+t)%k ; to undo, value at i goes to (i+t)%k */
    for(int i=0;i<k;i++){ int j=(i+t)%k; A[lastr1][lastcols[j]]=va[i]; A[lastr2][lastcols[j]]=vb[i]; }
}

int main(int argc,char**argv){
    /* args: seed iters T0 T1 inputfile outfile */
    rs=argc>1?strtoull(argv[1],0,10):12345;
    long iters=argc>2?atol(argv[2]):1000000;
    double T0=argc>3?atof(argv[3]):1.5;
    double T1=argc>4?atof(argv[4]):0.02;
    const char*in=argc>5?argv[5]:0;
    const char*out=argc>6?argv[6]:"best.txt";
    if(in && readfile(in,A)){ printf("loaded %s\n",in); }
    else { /* dihedral default */
        for(int i=0;i<10;i++)for(int f=0;f<2;f++){
            int r=i*2+f;
            for(int j=0;j<10;j++)for(int g=0;g<2;g++){
                int c=j*2+g;
                int nj = f? ((10-j)%10) : j;
                A[r][c]= ((i+nj)%10)*2 + (f^g);
            }
        }
    }
    int cur=scoreall();
    savebest(cur);
    printf("start score %d\n",cur); fflush(stdout);
    for(long it=0; it<iters; it++){
        double T=T0*pow(T1/T0,(double)it/(double)iters);
        int delta; applymove(&delta);
        if(delta>-1000 && (delta>=0 || (rnd()%1000000) < (unsigned long long)(1000000.0*exp(delta/T)))){
            cur+=delta; savebest(cur);
        } else undomove();
        if((it&1023)==0 && rndi(4)==0) transpose();
        if((it%1000000)==0){ printf("it %ld cur %d best %d\n",it,cur,bestscore); fflush(stdout); writefile(out,bestA); }
    }
    writefile(out,bestA);
    printf("final best %d\n",bestscore);
    return 0;
}
