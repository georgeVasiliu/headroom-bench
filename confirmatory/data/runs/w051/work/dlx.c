#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define MAXR 30000

static int *L,*R,*U,*D,*CC,*ROW,*SZ,*ISPRIM;
static int nodes=0;
static int rootp, roots;
static int nprim=0;
static int bestn=-1;
static int bestlist[1200][7];
static int curlist[1200][7];
static int curdepth=0;
static clock_t tstart;
static double tlimit=60.0;
static long long nodecount=0;
static long long nodecap=400000000LL;
static int solved=0;

static int nrows=0;
static int rowcells[MAXR][7];
static int roworder[MAXR];

static int piece[8][7][2];
static int nshapes=0;

static int norm_shape(int cells[7][2], int out[7][2]){
    int mx=1000,my=1000;
    for(int i=0;i<7;i++){ if(cells[i][0]<mx)mx=cells[i][0]; if(cells[i][1]<my)my=cells[i][1]; }
    for(int i=0;i<7;i++){ out[i][0]=cells[i][0]-mx; out[i][1]=cells[i][1]-my; }
    // sort
    for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){
        if(out[j][0]<out[i][0] || (out[j][0]==out[i][0] && out[j][1]<out[i][1])){
            int a=out[i][0],b=out[i][1]; out[i][0]=out[j][0]; out[i][1]=out[j][1]; out[j][0]=a; out[j][1]=b;
        }
    }
    return 0;
}

static void build_shapes(void){
    int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    int all[8][7][2];
    int nall=0;
    int cur[7][2]; memcpy(cur,base,sizeof(cur));
    for(int r=0;r<4;r++){
        // rotate (x,y)->(y,-x)
        int tmp[7][2];
        for(int i=0;i<7;i++){ tmp[i][0]=cur[i][1]; tmp[i][1]=-cur[i][0]; }
        memcpy(cur,tmp,sizeof(tmp));
        int n1[7][2],n2[7][2];
        norm_shape(cur,n1);
        int refl[7][2];
        for(int i=0;i<7;i++){ refl[i][0]=-cur[i][0]; refl[i][1]=cur[i][1]; }
        norm_shape(refl,n2);
        // add n1
        int dup=0;
        for(int k=0;k<nall;k++){ if(memcmp(all[k],n1,sizeof(n1))==0){dup=1;break;} }
        if(!dup){ memcpy(all[nall],n1,sizeof(n1)); nall++; }
        dup=0;
        for(int k=0;k<nall;k++){ if(memcmp(all[k],n2,sizeof(n2))==0){dup=1;break;} }
        if(!dup){ memcpy(all[nall],n2,sizeof(n2)); nall++; }
    }
    nshapes=nall;
    memcpy(piece,all,sizeof(all));
}

static void add_row(int r){
    int first=nodes;
    int k=7;
    for(int j=0;j<k;j++){
        int c=rowcells[r][j];
        int h=2+c;
        int nd=nodes++;
        CC[nd]=h; ROW[nd]=r;
        U[nd]=U[h]; D[nd]=h; D[U[h]]=nd; U[h]=nd; SZ[h]++;
        if(j==0){ L[nd]=nd; R[nd]=nd; }
        else { L[nd]=L[first]; R[nd]=first; R[L[first]]=nd; L[first]=nd; }
    }
}

static void cover(int c){
    L[R[c]]=L[c]; R[L[c]]=R[c];
    if(ISPRIM[c]) nprim--;
    for(int i=D[c]; i!=c; i=D[i]){
        for(int j=R[i]; j!=i; j=R[j]){
            U[D[j]]=U[j]; D[U[j]]=D[j]; SZ[CC[j]]--;
        }
    }
}
static void uncover(int c){
    for(int i=U[c]; i!=c; i=U[i]){
        for(int j=L[i]; j!=i; j=L[j]){
            SZ[CC[j]]++; D[U[j]]=j; U[D[j]]=j;
        }
    }
    L[R[c]]=c; R[L[c]]=c;
    if(ISPRIM[c]) nprim++;
}

static int search(void){
    if(nprim==0){
        if(curdepth>bestn){
            bestn=curdepth;
            memcpy(bestlist,curlist,sizeof(curlist));
        }
        solved=1;
        return 1;
    }
    nodecount++;
    if(nodecount>nodecap) return 2;
    if((nodecount&0xFFFF)==0){
        double el=((double)(clock()-tstart))/CLOCKS_PER_SEC;
        if(el>tlimit) return 3;
    }
    int best=-1,bestsz=1<<30;
    for(int c=R[rootp]; c!=rootp; c=R[c]){
        if(SZ[c]<bestsz){ bestsz=SZ[c]; best=c; if(bestsz==0) break; }
    }
    if(bestsz==0 || best<0) return 0;
    int c=best;
    cover(c);
    for(int i=D[c]; i!=c; i=D[i]){
        // record row
        int r=ROW[i];
        if(r>=0){ memcpy(curlist[curdepth],rowcells[r],sizeof(rowcells[r])); }
        else { for(int q=0;q<7;q++){ curlist[curdepth][q]=-1; } }
        curdepth++;
        int j=R[i];
        while(j!=i){ cover(CC[j]); j=R[j]; }
        int res=search();
        if(res==1) return 1;
        if(res==2||res==3) return res;
        j=L[i];
        while(j!=i){ uncover(CC[j]); j=L[j]; }
        curdepth--;
    }
    uncover(c);
    return 0;
}

int main(int argc,char**argv){
    double tl = argc>1? atof(argv[1]) : 60.0;
    long seed = argc>2? atol(argv[2]) : 1;
    tlimit=tl;
    srand((unsigned)seed);
    build_shapes();
    // build rows
    nrows=0;
    for(int s=0;s<nshapes;s++){
        int maxx=0,maxy=0;
        for(int i=0;i<7;i++){ if(piece[s][i][0]>maxx)maxx=piece[s][i][0]; if(piece[s][i][1]>maxy)maxy=piece[s][i][1]; }
        for(int ty=0; ty+maxy<N; ty++){
            for(int tx=0; tx+maxx<N; tx++){
                for(int i=0;i<7;i++){
                    rowcells[nrows][i]= (ty+piece[s][i][1])*N + (tx+piece[s][i][0]);
                }
                nrows++;
            }
        }
    }
    fprintf(stderr,"rows=%d\n",nrows);
    // init
    int cap=600000;
    L=malloc(cap*sizeof(int)); R=malloc(cap*sizeof(int)); U=malloc(cap*sizeof(int)); D=malloc(cap*sizeof(int));
    CC=malloc(cap*sizeof(int)); ROW=malloc(cap*sizeof(int));
    SZ=malloc((NC+2)*sizeof(int)); ISPRIM=malloc((NC+2)*sizeof(int));
    rootp=0; roots=1;
    L[rootp]=R[rootp]=rootp;
    L[roots]=R[roots]=roots;
    for(int c=0;c<NC;c++){
        int i=2+c;
        U[i]=D[i]=i; SZ[i]=0;
        int x=c%N,y=c/N;
        int isp = ((x+y)%2==0);
        ISPRIM[i]=isp;
        if(isp){
            R[i]=rootp; L[i]=L[rootp]; R[L[rootp]]=i; L[rootp]=i;
            nprim++;
        } else {
            R[i]=roots; L[i]=L[roots]; R[L[roots]]=i; L[roots]=i;
        }
    }
    nodes=2+NC;
    // shuffle row order
    for(int i=0;i<nrows;i++) roworder[i]=i;
    for(int i=nrows-1;i>0;i--){ int j=rand()%(i+1); int t=roworder[i]; roworder[i]=roworder[j]; roworder[j]=t; }
    for(int k=0;k<nrows;k++) add_row(roworder[k]);
    // dummy rows: single even cell (leave empty)
    int dummycount=0;
    for(int c=0;c<NC;c++){
        int x=c%N,y=c/N;
        if(((x+y)%2)!=0) continue;
        int first=nodes;
        int h=2+c;
        int nd=nodes++;
        CC[nd]=h; ROW[nd]=-1-dummycount;
        U[nd]=U[h]; D[nd]=h; D[U[h]]=nd; U[h]=nd; SZ[h]++;
        L[nd]=nd; R[nd]=nd;
        dummycount++;
    }
    tstart=clock();
    int res=search();
    fprintf(stderr,"res=%d nodes=%lld bestn=%d\n",res,nodecount,bestn);
    if(bestn>0){
        FILE*f=fopen("/work/sol_c.txt","w");
        int cnt=0;
        for(int i=0;i<bestn;i++){
            if(bestlist[i][0]<0) continue;
            cnt++;
            for(int j=0;j<7;j++){
                int c=bestlist[i][j];
                fprintf(f,"%d %d ",c%N,c/N);
            }
            fprintf(f,"\n");
        }
        fclose(f);
        printf("SCORE %d\n",cnt);
    } else printf("none\n");
    return 0;
}
