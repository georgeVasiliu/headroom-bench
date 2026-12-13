#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <limits.h>
#include <sys/time.h>

static int W=47,H=47;
#define MAXC 3000
#define MAXN 500000
static int ncols, root;
static int L[MAXN],R[MAXN],U[MAXN],D[MAXN],C[MAXN];
static int size_[MAXC];
static int nnodes;
static int rowid[MAXN];
static int pcells[40000][7]; /* cell index */
static int nsol, sol[400];
static long long nodecount, nodelimit;
static double timelimit; static struct timeval t0;
static int timeout_flag;

static double elapsed(){struct timeval t;gettimeofday(&t,0);return (t.tv_sec-t0.tv_sec)+(t.tv_usec-t0.tv_usec)*1e-6;}

static int init_node(int c){
    int n=nnodes++;
    C[n]=c; size_[c]++;
    U[n]=U[c]; D[n]=c; D[U[c]]=n; U[c]=n;
    return n;
}
static void cover(int c){
    R[L[c]]=R[c]; L[R[c]]=L[c];
    for(int i=D[c];i!=c;i=D[i])
        for(int j=R[i];j!=i;j=R[j]){ U[D[j]]=U[j]; D[U[j]]=D[j]; size_[C[j]]--; }
}
static void uncover(int c){
    for(int i=U[c];i!=c;i=U[i])
        for(int j=L[i];j!=i;j=L[j]){ U[D[j]]=j; D[U[j]]=j; size_[C[j]]++; }
    R[L[c]]=c; L[R[c]]=c;
}
static int search(int budget){
    if((++nodecount & 0xff)==0){
        if(nodecount>nodelimit){timeout_flag=1;return 0;}
        if(elapsed()>timelimit){timeout_flag=1;return 0;}
    }
    if(R[root]==root) return 1; if(getenv("DBG") && nodecount<12){fprintf(stderr,"node %lld nsol=%d budget=%d minc=",nodecount,nsol,budget);}
    int best=-1,bs=INT_MAX;
    for(int c=R[root];c!=root;c=R[c]){ if(size_[c]<bs){bs=size_[c];best=c; if(bs==0)break;} }
    if(bs==0){
        if(getenv("DBG2")&&nodecount<20)fprintf(stderr,"node %lld bs0 col=%d nsol=%d\n",nodecount,best,nsol);
        if(budget==0) return 0;
        cover(best);
        int r=search(budget-1);
        uncover(best);
        return r;
    }
    int c=best; if(getenv("DBG") && nodecount<12)fprintf(stderr,"%d size=%d\n",best,bs);
    cover(c);
    for(int rr=D[c];rr!=c;rr=D[rr]){
        for(int j=R[rr];j!=rr;j=R[j]) cover(C[j]);
        sol[nsol++]=rowid[rr];
        if(search(budget)) return 1;
        nsol--;
        for(int j=L[rr];j!=rr;j=L[j]) uncover(C[j]);
    }
    uncover(c);
    if(budget>0){
        cover(c);
        int r=search(budget-1);
        uncover(c);
        if(r) return 1;
    }
    return 0;
}
static int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static void normshape(int cells[7][2],int out[7][2]){
    int mx=999,my=999;
    for(int i=0;i<7;i++){if(cells[i][0]<mx)mx=cells[i][0];if(cells[i][1]<my)my=cells[i][1];}
    for(int i=0;i<7;i++){out[i][0]=cells[i][0]-mx;out[i][1]=cells[i][1]-my;}
    for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(out[j][0]<out[i][0]||(out[j][0]==out[i][0]&&out[j][1]<out[i][1])){int a=out[i][0],b=out[i][1];out[i][0]=out[j][0];out[i][1]=out[j][1];out[j][0]=a;out[j][1]=b;}
}
static int shapes[8][7][2]; static int nshapes;
static void addshape(int s[7][2]){
    int n[7][2]; normshape(s,n);
    for(int k=0;k<nshapes;k++){int same=1;for(int i=0;i<7;i++)if(shapes[k][i][0]!=n[i][0]||shapes[k][i][1]!=n[i][1]){same=0;break;} if(same)return;}
    memcpy(shapes[nshapes],n,sizeof(n)); nshapes++;
}
static void genshapes(){
    int cur[7][2]; for(int i=0;i<7;i++){cur[i][0]=P[i][0];cur[i][1]=P[i][1];}
    for(int rot=0;rot<4;rot++){
        int nx[7][2]; for(int i=0;i<7;i++){nx[i][0]=cur[i][1];nx[i][1]=-cur[i][0];}
        memcpy(cur,nx,sizeof(nx));
        addshape(cur);
        int mir[7][2]; for(int i=0;i<7;i++){mir[i][0]=-cur[i][0];mir[i][1]=cur[i][1];}
        addshape(mir);
    }
}
static int cand[40000][7];
static int ncand;
int main(int argc,char**argv){
    int budget=4; nodelimit=200000000LL; timelimit=30; const char*outf="best.txt"; unsigned seed=12345;
    for(int i=1;i<argc;i++){ if(!strcmp(argv[i],"-b"))budget=atoi(argv[++i]); else if(!strcmp(argv[i],"-n"))nodelimit=atoll(argv[++i]); else if(!strcmp(argv[i],"-t"))timelimit=atof(argv[++i]); else if(!strcmp(argv[i],"-o"))outf=argv[++i]; else if(!strcmp(argv[i],"-seed"))seed=atoi(argv[++i]); else if(!strcmp(argv[i],"-W"))W=atoi(argv[++i]); else if(!strcmp(argv[i],"-H"))H=atoi(argv[++i]); }
    srand(seed);
    gettimeofday(&t0,0);
    genshapes();
    ncols=W*H; root=ncols; nnodes=ncols+1;
    for(int c=0;c<ncols;c++){size_[c]=0;L[c]=c-1;R[c]=c+1;U[c]=c;D[c]=c;}
    L[0]=root; R[root-1]=root; R[root]=0; L[root]=root-1; U[root]=D[root]=root; size_[root]=0;
    ncand=0;
    for(int s=0;s<nshapes;s++)
        for(int dx=-4;dx<W+4;dx++)for(int dy=-4;dy<H+4;dy++){
            int ok=1; int cs[7];
            for(int i=0;i<7;i++){int x=shapes[s][i][0]+dx,y=shapes[s][i][1]+dy; if(x<0||x>=W||y<0||y>=H){ok=0;break;} cs[i]=y*W+x;}
            if(!ok)continue;
            for(int i=0;i<7;i++) cand[ncand][i]=cs[i];
            ncand++;
        }
    /* shuffle */
    for(int i=ncand-1;i>0;i--){int j=rand()%(i+1); for(int k=0;k<7;k++){int t=cand[i][k];cand[i][k]=cand[j][k];cand[j][k]=t;}}
    for(int p=0;p<ncand;p++){
        int nds[7];
        for(int i=0;i<7;i++){nds[i]=init_node(cand[p][i]); rowid[nds[i]]=p; memcpy(pcells[p],cand[p],sizeof(cand[p]));}
        for(int i=0;i<7;i++){R[nds[i]]=nds[(i+1)%7];L[nds[i]]=nds[(i+6)%7];}
    }
    fprintf(stderr,"shapes=%d placements=%d nodes=%d\n",nshapes,ncand,nnodes);
    int found=search(budget);
    fprintf(stderr,"found=%d nodes=%lld time=%.2f timeout=%d\n",found,nodecount,elapsed(),timeout_flag);
    if(found){
        FILE*f=fopen(outf,"w");
        for(int i=0;i<nsol;i++){int p=sol[i];for(int j=0;j<7;j++)fprintf(f,"%d %d ",pcells[p][j]%W,pcells[p][j]/W);fprintf(f,"\n");}
        fclose(f);
        printf("SCORE %d\n",nsol);
    } else printf("NONE\n");
    return 0;
}
