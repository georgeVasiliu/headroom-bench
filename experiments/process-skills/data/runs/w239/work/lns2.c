#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/time.h>
#include <limits.h>
static int W=47,H=47,NC;
#define MAXP 20000
#define MAXN 400000
static int pl[MAXP][7]; static int np;
static int *cellpl[2209]; static int cellpln[2209]; static int cellcap[2209];
static int occ[2209];
static int placed[MAXP], nplaced;
static int bestn; static int bestsol[MAXP];
static struct timeval t0; static double elapsed(){struct timeval t;gettimeofday(&t,0);return (t.tv_sec-t0.tv_sec)+(t.tv_usec-t0.tv_usec)*1e-6;}
static int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static int shapes[8][7][2]; static int nshapes;
static void normshape(int c[7][2],int o[7][2]){int mx=999,my=999;for(int i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}for(int i=0;i<7;i++){o[i][0]=c[i][0]-mx;o[i][1]=c[i][1]-my;}for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(o[j][0]<o[i][0]||(o[j][0]==o[i][0]&&o[j][1]<o[i][1])){int a=o[i][0],b=o[i][1];o[i][0]=o[j][0];o[i][1]=o[j][1];o[j][0]=a;o[j][1]=b;}}
static void addshape(int s[7][2]){int n[7][2];normshape(s,n);for(int k=0;k<nshapes;k++){int same=1;for(int i=0;i<7;i++)if(shapes[k][i][0]!=n[i][0]||shapes[k][i][1]!=n[i][1]){same=0;break;}if(same)return;}for(int i=0;i<7;i++){shapes[nshapes][i][0]=n[i][0];shapes[nshapes][i][1]=n[i][1];}nshapes++;}
static void genshapes(){int cur[7][2];for(int i=0;i<7;i++){cur[i][0]=P[i][0];cur[i][1]=P[i][1];}for(int r=0;r<4;r++){int nx[7][2];for(int i=0;i<7;i++){nx[i][0]=cur[i][1];nx[i][1]=-cur[i][0];}for(int i=0;i<7;i++){cur[i][0]=nx[i][0];cur[i][1]=nx[i][1];}addshape(cur);int m[7][2];for(int i=0;i<7;i++){m[i][0]=-cur[i][0];m[i][1]=cur[i][1];}addshape(m);}}

/* ---- region exact max-packing via DLX with holes ---- */
static int colof[2209];
static int L[MAXN],R[MAXN],U[MAXN],D[MAXN],C[MAXN];
static int size_[2300];
static int nnodes, root, ncols;
static int rowid[MAXN];
static int rowcells[6000][7]; static int nrows;
static int solq[600]; static int nsolq;
static long long ncount, nlimit;
static int timed_out;
static void inode(int c,int r){int n=nnodes++;C[n]=c;size_[c]++;U[n]=U[c];D[n]=c;D[U[c]]=n;U[c]=n;rowid[n]=r;}
static void cov(int c){R[L[c]]=R[c];L[R[c]]=L[c];for(int i=D[c];i!=c;i=D[i])for(int j=R[i];j!=i;j=R[j]){U[D[j]]=U[j];D[U[j]]=D[j];size_[C[j]]--;}}
static void unc(int c){for(int i=U[c];i!=c;i=U[i])for(int j=L[i];j!=i;j=L[j]){U[D[j]]=j;D[U[j]]=j;size_[C[j]]++;}R[L[c]]=c;L[R[c]]=c;}
static int dfs(int budget){
    if((++ncount&0x3ff)==0){ if(ncount>nlimit||elapsed()>1e9){timed_out=1;return 0;} }
    if(R[root]==root)return 1;
    int best=-1,bs=INT_MAX;
    for(int c=R[root];c!=root;c=R[c])if(size_[c]<bs){bs=size_[c];best=c;if(bs==0)break;}
    if(bs==0){ if(budget==0)return 0; cov(best); int r=dfs(budget-1); unc(best); return r; }
    cov(best);
    for(int rr=D[best];rr!=best;rr=D[rr]){
        for(int j=R[rr];j!=rr;j=R[j])cov(C[j]);
        solq[nsolq++]=rowid[rr];
        if(dfs(budget))return 1;
        nsolq--;
        for(int j=L[rr];j!=rr;j=L[j])unc(C[j]);
    }
    unc(best);
    if(budget>0){cov(best);int r=dfs(budget-1);unc(best);if(r)return 1;}
    return 0;
}
static int inS[2209]; static int qstamp[MAXP];
static int solve_region(int *cells,int ncells,int *outp){
    /* returns number of pieces; outp filled */
    for(int i=0;i<ncells;i++){colof[cells[i]]=i;inS[cells[i]]=1;}
    ncols=ncells; root=ncols; nnodes=ncols+1;
    for(int c=0;c<ncols;c++){size_[c]=0;L[c]=c-1;R[c]=c+1;U[c]=c;D[c]=c;}
    L[0]=root;R[root-1]=root;R[root]=0;L[root]=root-1;U[root]=D[root]=root;size_[root]=0;
    nrows=0; int stamp=1;
    for(int i=0;i<ncells;i++){int c=cells[i];
        for(int k=0;k<cellpln[c];k++){int q=cellpl[c][k];
            if(qstamp[q]==stamp)continue;
            int ok=1;for(int j=0;j<7;j++)if(!inS[pl[q][j]]){ok=0;break;}
            qstamp[q]=stamp;
            if(!ok)continue;
            for(int j=0;j<7;j++)rowcells[nrows][j]=colof[pl[q][j]];
            /* link */
            int nds[7];
            for(int j=0;j<7;j++){nds[j]=nnodes++;C[nds[j]]=rowcells[nrows][j];size_[C[nds[j]]]++;U[nds[j]]=U[C[nds[j]]];D[nds[j]]=C[nds[j]];D[U[C[nds[j]]]]=nds[j];U[C[nds[j]]]=nds[j];rowid[nds[j]]=nrows;}
            for(int j=0;j<7;j++){R[nds[j]]=nds[(j+1)%7];L[nds[j]]=nds[(j+6)%7];}
            nrows++;
        }
    }
    /* find max pieces: iterate budget from ncells%7 upward */
    int b0=ncells%7;
    int result=-1;
    for(int b=b0;b<=ncells;b+=7){
        nsolq=0;ncount=0;nlimit=3000000;timed_out=0;
        if(dfs(b)){result=nsolq;break;}
        if(timed_out)break;
    }
    if(result>0){
        for(int i=0;i<result;i++){int r=solq[i];int cell0=cells[rowcells[r][0]];int p=-1;
            for(int k=0;k<cellpln[cell0]&&p<0;k++){int q=cellpl[cell0][k];int cnt=0;for(int j=0;j<7;j++)for(int i2=0;i2<7;i2++)if(pl[q][j]==cells[rowcells[r][i2]])cnt++;if(cnt==7)p=q;}
            outp[i]=p;
        }
    }
    for(int i=0;i<ncells;i++){inS[cells[i]]=0;}
    return result;
}
int main(int argc,char**argv){
    double timelimit=20; unsigned seed=1; const char*outf="best.txt"; const char*seedf="seed.txt";
    for(int i=1;i<argc;i++){if(!strcmp(argv[i],"-t"))timelimit=atof(argv[++i]);else if(!strcmp(argv[i],"-seed"))seed=atoi(argv[++i]);else if(!strcmp(argv[i],"-o"))outf=argv[++i];else if(!strcmp(argv[i],"-s"))seedf=argv[++i];}
    gettimeofday(&t0,0); srand(seed);
    NC=W*H; genshapes(); np=0;
    for(int s=0;s<nshapes;s++)for(int dx=-4;dx<W+4;dx++)for(int dy=-4;dy<H+4;dy++){int ok=1;for(int i=0;i<7;i++){int x=shapes[s][i][0]+dx,y=shapes[s][i][1]+dy;if(x<0||x>=W||y<0||y>=H){ok=0;break;}pl[np][i]=y*W+x;}if(ok)np++;}
    for(int c=0;c<NC;c++){cellpln[c]=0;cellcap[c]=64;cellpl[c]=malloc(sizeof(int)*64);}
    for(int q=0;q<np;q++)for(int i=0;i<7;i++){int c=pl[q][i];if(cellpln[c]>=cellcap[c]){cellcap[c]*=2;cellpl[c]=realloc(cellpl[c],sizeof(int)*cellcap[c]);}cellpl[c][cellpln[c]++]=q;}
    FILE*f=fopen(seedf,"r"); char line[512];
    while(fgets(line,sizeof(line),f)){int v[14];int n=0;char*tok=strtok(line," \n");while(tok&&n<14){v[n++]=atoi(tok);tok=strtok(NULL," \n");}if(n<14)continue;
        int cells[7];for(int i=0;i<7;i++)cells[i]=v[2*i+1]*W+v[2*i];int p=-1;
        for(int k=0;k<cellpln[cells[0]]&&p<0;k++){int q=cellpl[cells[0]][k];int cnt=0;for(int j=0;j<7;j++)for(int i2=0;i2<7;i2++)if(pl[q][j]==cells[i2])cnt++;if(cnt==7)p=q;}
        for(int i=0;i<7;i++)occ[pl[p][i]]=1;placed[nplaced++]=p;}
    fclose(f);
    fprintf(stderr,"seed %d\n",nplaced);
    bestn=nplaced;memcpy(bestsol,placed,sizeof(int)*nplaced);
    long long iters=0;
    static int S[2209];static int outp[600];
    while(elapsed()<timelimit){
        iters++;
        int tx,ty;
        if(rand()%10<7){int found=-1;for(int t=0;t<300;t++){int c=rand()%NC;if(!occ[c]){found=c;break;}}if(found<0){tx=rand()%W;ty=rand()%H;}else{tx=found%W;ty=found/W;}}
        else{tx=rand()%W;ty=rand()%H;}
        int r=4+rand()%5;
        int x0=tx-r,x1=tx+r,y0=ty-r,y1=ty+r;
        if(x0<0)x0=0;if(y0<0)y0=0;if(x1>=W)x1=W-1;if(y1>=H)y1=H-1;
        int rem=0;
        for(int i=nplaced-1;i>=0;i--){int p=placed[i];int inter=0;for(int j=0;j<7;j++){int x=pl[p][j]%W,y=pl[p][j]/W;if(x>=x0&&x<=x1&&y>=y0&&y<=y1){inter=1;break;}}if(inter){for(int j=0;j<7;j++)occ[pl[p][j]]=0;placed[i]=placed[--nplaced];rem++;}}
        /* S = cells of removed pieces + uncovered cells in box */
        int ns=0;
        for(int c=0;c<NC;c++)if(!occ[c]){int x=c%W,y=c/W;if(x>=x0&&x<=x1&&y>=y0&&y<=y1)S[ns++]=c;}
        /* also cells of removed pieces outside box are already uncovered (occ=0) but outside box: include all uncovered cells adjacent to box? Simpler: include ALL uncovered cells in the whole board -> too big. Instead include uncovered cells within box expanded by 3 */
        int ex0=x0-3,ex1=x1+3,ey0=y0-3,ey1=y1+3;if(ex0<0)ex0=0;if(ey0<0)ey0=0;if(ex1>=W)ex1=W-1;if(ey1>=H)ey1=H-1;
        ns=0;
        for(int c=0;c<NC;c++)if(!occ[c]){int x=c%W,y=c/W;if(x>=ex0&&x<=ex1&&y>=ey0&&y<=ey1)S[ns++]=c;}
        if(ns<7){ /* restore */ }
        else{
            int got=solve_region(S,ns,outp);
            if(got>rem){ for(int i=0;i<got;i++){for(int j=0;j<7;j++)occ[pl[outp[i]][j]]=1;placed[nplaced++]=outp[i];} }
            else if(got>=0){ for(int i=0;i<got;i++){for(int j=0;j<7;j++)occ[pl[outp[i]][j]]=1;placed[nplaced++]=outp[i];} }
        }
        if(nplaced>bestn){bestn=nplaced;memcpy(bestsol,placed,sizeof(int)*nplaced);
            FILE*g=fopen(outf,"w");for(int i=0;i<nplaced;i++){int p=placed[i];for(int j=0;j<7;j++)fprintf(g,"%d %d ",pl[p][j]%W,pl[p][j]/W);fprintf(g,"\n");}fclose(g);
            fprintf(stderr,"it %lld best=%d t=%.1f\n",iters,bestn,elapsed());}
        if(nplaced<bestn){ nplaced=0;for(int c=0;c<NC;c++)occ[c]=0;for(int i=0;i<bestn;i++){int p=bestsol[i];for(int j=0;j<7;j++)occ[pl[p][j]]=1;placed[nplaced++]=p;} }
    }
    printf("BEST %d iters=%lld\n",bestn,iters);
    return 0;
}
