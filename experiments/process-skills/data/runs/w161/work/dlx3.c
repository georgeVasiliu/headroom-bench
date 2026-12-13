#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXW 64
static int W,H,NC,MAXP;
static const int PX[7]={0,0,0,0,1,2,2};
static const int PY[7]={0,1,2,3,1,0,1};
int shapes[8][7][2]; int nshapes=0;
static int *L,*R,*U,*D,*Cc,*sz,*rowid_;
static int nodecount;
static int (*pl)[7];
static int npl=0;
static int cur[3000]; static int ncur;
static int bestsol[3000]; static int bestn; static int best;
static int holesmax=4;
static long nodes; static long nodeLimit; static int stopflag;
static int *deadcols; static int ndead;
static int *stackcol; static int dbgdepth=0;

static void addshape(int pts[7][2]){
    int mx=99,my=99;
    for(int i=0;i<7;i++){ if(pts[i][0]<mx)mx=pts[i][0]; if(pts[i][1]<my)my=pts[i][1];}
    for(int i=0;i<7;i++){ shapes[nshapes][i][0]=pts[i][0]-mx; shapes[nshapes][i][1]=pts[i][1]-my; }
    nshapes++;
}
static int hasShape(int pts[7][2]){
    int mx=99,my=99;
    for(int i=0;i<7;i++){ if(pts[i][0]<mx)mx=pts[i][0]; if(pts[i][1]<my)my=pts[i][1];}
    for(int s=0;s<nshapes;s++){
        int cnt=0;
        for(int i=0;i<7;i++) for(int j=0;j<7;j++)
            if(shapes[s][j][0]==pts[i][0]-mx && shapes[s][j][1]==pts[i][1]-my) cnt++;
        if(cnt==7) return 1;
    }
    return 0;
}
static void buildShapes(){
    int c7[7][2];
    for(int i=0;i<7;i++){c7[i][0]=PX[i];c7[i][1]=PY[i];}
    for(int r=0;r<4;r++){
        int t[7][2];
        for(int i=0;i<7;i++){t[i][0]=c7[i][1];t[i][1]=-c7[i][0];}
        for(int i=0;i<7;i++){c7[i][0]=t[i][0];c7[i][1]=t[i][1];}
        if(!hasShape(c7)) addshape(c7);
        int m[7][2];
        for(int i=0;i<7;i++){m[i][0]=-c7[i][0];m[i][1]=c7[i][1];}
        if(!hasShape(m)) addshape(m);
    }
}
static void cover(int c){
    L[R[c]]=L[c]; R[L[c]]=R[c];
    for(int i=D[c]; i!=c; i=D[i]){
        for(int j=R[i]; j!=i; j=R[j]){
            D[U[j]]=D[j]; U[D[j]]=U[j];
            if(--sz[Cc[j]]==0) deadcols[ndead++]=Cc[j];
        }
    }
}
static void uncover(int c){
    for(int i=U[c]; i!=c; i=U[i]){
        for(int j=L[i]; j!=i; j=L[j]){
            if(sz[Cc[j]]==0) ndead--;
            sz[Cc[j]]++;
            D[U[j]]=j; U[D[j]]=j;
        }
    }
    L[R[c]]=c; R[L[c]]=c;
}
static void saveSol(){
    FILE*f=fopen("best.txt","w");
    for(int i=0;i<bestn;i++){
        int k=bestsol[i];
        for(int j=0;j<7;j++) fprintf(f,"%d %d ", pl[k][j]%W, pl[k][j]/W);
        fprintf(f,"\n");
    }
    fclose(f);
}
static void search(int pieces,int active,int holes){
    if(holes+ndead>holesmax) return;
    if(pieces+active/7<=best) return;
    if(++nodes>nodeLimit){ stopflag=1; return; }
    if(dbgdepth<3) fprintf(stderr,"%*s search pieces=%d active=%d holes=%d ndead=%d\n",dbgdepth*2,"",pieces,active,holes,ndead);
    if(R[0]==0){
        if(pieces>best){ best=pieces; bestn=ncur; memcpy(bestsol,cur,sizeof(int)*ncur); saveSol();
            fprintf(stderr,"  best=%d\n",best); }
        return;
    }
    int c;
    if(ndead>0){
        c=deadcols[--ndead];
        cover(c);
        search(pieces,active-1,holes+1);
        uncover(c);
        deadcols[ndead++]=c;
        return;
    }
    int bs=100000; c=-1;
    if(dbgdepth<3) { int cnt=0; for(int j=R[0];j!=0;j=R[j])cnt++; fprintf(stderr,"%*s scan headers=%d\n",dbgdepth*2,"",cnt); }
    for(int j=R[0]; j!=0; j=R[j]) if(sz[j]<bs){bs=sz[j];c=j;}
    if(dbgdepth<3) fprintf(stderr,"%*s choose c=%d sz=%d\n",dbgdepth*2,"",c,sz[c]);
    cover(c); dbgdepth++;
    for(int i=D[c]; i!=c; i=D[i]){
        int row=rowid_[i];
        for(int j=R[i]; j!=i; j=R[j]) cover(Cc[j]);
        cur[ncur++]=row;
        search(pieces+1,active-7,holes);
        ncur--;
        for(int j=L[i]; j!=i; j=L[j]) uncover(Cc[j]);
        if(stopflag) { uncover(c); dbgdepth--; return; }
    }
    dbgdepth--; uncover(c);
    if(holes<holesmax){
        cover(c);
        search(pieces,active-1,holes+1);
        uncover(c);
    }
}
int main(int argc,char**argv){
    W=argc>1?atoi(argv[1]):47;
    H=argc>2?atoi(argv[2]):47;
    nodeLimit=argc>3?atol(argv[3]):1000000;
    holesmax=argc>4?atoi(argv[4]):4;
    NC=W*H;
    buildShapes();
    int maxpl=8*(W)*(H);
    pl=malloc(sizeof(int)*7*maxpl);
    for(int s=0;s<nshapes;s++){
        int w=0,h=0;
        for(int i=0;i<7;i++){ if(shapes[s][i][0]>w)w=shapes[s][i][0]; if(shapes[s][i][1]>h)h=shapes[s][i][1]; }
        for(int dx=0;dx+w<W;dx++) for(int dy=0;dy+h<H;dy++){
            for(int i=0;i<7;i++) pl[npl][i]=(shapes[s][i][1]+dy)*W+(shapes[s][i][0]+dx);
            npl++;
        }
    }
    int NN=NC+1+npl*7+10;
    L=malloc(4*NN);R=malloc(4*NN);U=malloc(4*NN);D=malloc(4*NN);Cc=malloc(4*NN);rowid_=malloc(4*NN);
    sz=malloc(4*(NC+1)); deadcols=malloc(4*NC+64);
    // root=0, headers 1..NC
    R[0]=1; L[0]=NC;
    for(int i=1;i<=NC;i++){ L[i]=i-1; R[i]=(i==NC)?0:i+1; U[i]=D[i]=i; sz[i]=0; Cc[i]=i; }
    nodecount=NC+1;
    for(int r=0;r<npl;r++){
        int first=nodecount;
        for(int j=0;j<7;j++){
            int n=nodecount++;
            Cc[n]=pl[r][j]+1; rowid_[n]=r;
            U[n]=U[Cc[n]]; D[n]=Cc[n]; D[U[Cc[n]]]=n; U[Cc[n]]=n; sz[Cc[n]]++;
            if(j==0){ L[n]=n; R[n]=n; }
            else { int pv=n-1; L[n]=L[first]; R[n]=first; R[L[first]]=n; L[first]=n; }
        }
    }
    fprintf(stderr,"board %dx%d cells=%d placements=%d nodes=%d\n",W,H,NC,npl,nodecount);
    best=0;bestn=0;ncur=0;ndead=0;nodes=0;stopflag=0;
    time_t t0=time(NULL);
    search(0,NC,0);
    printf("best=%d nodes=%ld time=%ld\n",best,nodes,(long)(time(NULL)-t0));
    return 0;
}
