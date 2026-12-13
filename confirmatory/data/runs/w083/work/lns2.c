#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define MAXP 16000

int sh[8][7][2]; int NS=0;
int np=0;
int pc[MAXP][7];
int pminx[MAXP],pminy[MAXP],pmaxx[MAXP],pmaxy[MAXP];
int cellpl[NC][64]; int celln[NC];

int board[NC];
int snap[NC];
int count=0;

unsigned long long rs=88172645463325252ULL;
static inline unsigned rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>11); }

void normshape(int cells[7][2], int out[7][2]){
    int mx=1000,my=1000,i;
    for(i=0;i<7;i++){ if(cells[i][0]<mx)mx=cells[i][0]; if(cells[i][1]<my)my=cells[i][1]; }
    int tmp[7][2];
    for(i=0;i<7;i++){ tmp[i][0]=cells[i][0]-mx; tmp[i][1]=cells[i][1]-my; }
    for(int a=0;a<7;a++)for(int b=a+1;b<7;b++)
        if(tmp[b][0]<tmp[a][0]||(tmp[b][0]==tmp[a][0]&&tmp[b][1]<tmp[a][1])){
            int t0=tmp[a][0],t1=tmp[a][1]; tmp[a][0]=tmp[b][0];tmp[a][1]=tmp[b][1];tmp[b][0]=t0;tmp[b][1]=t1; }
    for(i=0;i<7;i++){out[i][0]=tmp[i][0];out[i][1]=tmp[i][1];}
}
int same(int a[7][2],int b[7][2]){ for(int i=0;i<7;i++) if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1]) return 0; return 1;}
void buildshapes(){
    int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    int cur[7][2],tmp[7][2];
    for(int i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
    int cand[8][7][2]; int ncand=0;
    for(int r=0;r<4;r++){
        for(int i=0;i<7;i++){tmp[i][0]=cur[i][1];tmp[i][1]=-cur[i][0];}
        for(int i=0;i<7;i++){cur[i][0]=tmp[i][0];cur[i][1]=tmp[i][1];}
        int a[7][2]; normshape(cur,a);
        int dup=0; for(int k=0;k<ncand;k++) if(same(cand[k],a)) dup=1;
        if(!dup){ for(int i=0;i<7;i++){cand[ncand][i][0]=a[i][0];cand[ncand][i][1]=a[i][1];} ncand++; }
        int mir[7][2];
        for(int i=0;i<7;i++){mir[i][0]=-cur[i][0];mir[i][1]=cur[i][1];}
        normshape(mir,a);
        dup=0; for(int k=0;k<ncand;k++) if(same(cand[k],a)) dup=1;
        if(!dup){ for(int i=0;i<7;i++){cand[ncand][i][0]=a[i][0];cand[ncand][i][1]=a[i][1];} ncand++; }
    }
    NS=ncand;
    for(int k=0;k<ncand;k++) for(int i=0;i<7;i++){sh[k][i][0]=cand[k][i][0]; sh[k][i][1]=cand[k][i][1];}
}
void buildplacements(){
    for(int c=0;c<NC;c++) celln[c]=0;
    np=0;
    for(int s=0;s<NS;s++){
        int w=0,h=0;
        for(int i=0;i<7;i++){ if(sh[s][i][0]>w)w=sh[s][i][0]; if(sh[s][i][1]>h)h=sh[s][i][1]; }
        w++;h++;
        for(int ox=0;ox+w<=N;ox++) for(int oy=0;oy+h<=N;oy++){
            int p=np;
            for(int i=0;i<7;i++) pc[p][i]=(sh[s][i][0]+ox)*N+(sh[s][i][1]+oy);
            pminx[p]=ox;pminy[p]=oy;pmaxx[p]=ox+w-1;pmaxy[p]=oy+h-1;
            for(int i=0;i<7;i++){ int c=pc[p][i]; cellpl[c][celln[c]++]=p; }
            np++;
        }
    }
}
// map a cell set to placement id (or -1)
int findplace(int cells[7][2]){
    // brute force over placements matching minx/miny
    int mnx=99,mny=99;
    for(int i=0;i<7;i++){ if(cells[i][0]<mnx)mnx=cells[i][0]; if(cells[i][1]<mny)mny=cells[i][1]; }
    for(int p=0;p<np;p++){
        if(pminx[p]!=mnx||pminy[p]!=mny) continue;
        int ok=1;
        for(int i=0;i<7;i++){ int f=0;
            for(int t=0;t<7;t++) if(pc[p][t]/N==cells[i][0]&&pc[p][t]%N==cells[i][1]){f=1;break;}
            if(!f){ok=0;break;} }
        if(ok) return p;
    }
    return -1;
}
void loadseed(const char*fn){
    for(int c=0;c<NC;c++) board[c]=-1;
    count=0;
    FILE*f=fopen(fn,"r");
    if(!f){ fprintf(stderr,"no seed\n"); return; }
    char line[4096];
    while(fgets(line,sizeof(line),f)){
        int v[14]; int k=0; char*p=line;
        while(k<14){ int x,y; if(sscanf(p,"%d %d",&x,&y)!=2) break; v[2*k]=x;v[2*k+1]=y;k++; 
            while(*p&&*p!=' ')p++; while(*p==' ')p++; }
        if(k<7) continue;
        int cells[7][2]; int ok=1;
        for(int i=0;i<7;i++){cells[i][0]=v[2*i];cells[i][1]=v[2*i+1]; if(v[2*i]<0||v[2*i]>=N||v[2*i+1]<0||v[2*i+1]>=N)ok=0;}
        if(!ok) continue;
        int pp=findplace(cells);
        if(pp<0){ fprintf(stderr,"bad piece\n"); continue; }
        int clash=0; for(int t=0;t<7;t++) if(board[pc[pp][t]]>=0) clash=1;
        if(clash) continue;
        for(int t=0;t<7;t++) board[pc[pp][t]]=pp;
        count++;
    }
    fclose(f);
    fprintf(stderr,"seed count=%d\n",count);
}
void greedy_init(){
    for(int c=0;c<NC;c++) board[c]=-1;
    count=0;
    static int ord[NC];
    for(int i=0;i<NC;i++) ord[i]=i;
    for(int i=NC-1;i>0;i--){ int j=rnd()%(i+1); int t=ord[i];ord[i]=ord[j];ord[j]=t; }
    for(int i=0;i<NC;i++){
        int c=ord[i]; if(board[c]>=0) continue;
        int cand[64]; int nc=0;
        for(int k=0;k<celln[c];k++){ int p=cellpl[c][k]; int ok=1;
            for(int t=0;t<7;t++) if(board[pc[p][t]]>=0){ok=0;break;}
            if(ok) cand[nc++]=p; }
        if(nc==0) continue;
        int p=cand[rnd()%nc];
        for(int t=0;t<7;t++) board[pc[p][t]]=p;
        count++;
    }
}
int rem[1024];
static int freecells[NC];
static int candbuf[64];

int refill(int rx0,int ry0,int rx1,int ry1,int mode){
    int nf=0;
    for(int x=rx0;x<rx1;x++) for(int y=ry0;y<ry1;y++){ int c=x*N+y; if(board[c]<0) freecells[nf++]=c; }
    if(mode==0){ for(int i=nf-1;i>0;i--){ int j=rnd()%(i+1); int t=freecells[i];freecells[i]=freecells[j];freecells[j]=t; } }
    else if(mode==1){ /* keep raster */ }
    else { /* reverse raster */ for(int i=0;i<nf/2;i++){int t=freecells[i];freecells[i]=freecells[nf-1-i];freecells[nf-1-i]=t;} }
    int added=0;
    for(int i=0;i<nf;i++){
        int c=freecells[i]; if(board[c]>=0) continue;
        int nc=0;
        for(int k=0;k<celln[c];k++){ int p=cellpl[c][k];
            if(pminx[p]<rx0||pminy[p]<ry0||pmaxx[p]>=rx1||pmaxy[p]>=ry1) continue;
            int ok=1; for(int t=0;t<7;t++) if(board[pc[p][t]]>=0){ok=0;break;}
            if(ok) candbuf[nc++]=p; }
        if(nc==0) continue;
        int p=candbuf[rnd()%nc];
        for(int t=0;t<7;t++) board[pc[p][t]]=p;
        added++;
    }
    return added;
}

int tmpboard[NC];
int do_move(int wx,int wy,int ww,int wh){
    int rx0=wx-3, ry0=wy-3, rx1=wx+ww+3, ry1=wy+wh+3;
    if(rx0<0)rx0=0; if(ry0<0)ry0=0; if(rx1>N)rx1=N; if(ry1>N)ry1=N;
    memcpy(snap,board,sizeof(board));
    int oldcount=count;
    int nrem=0;
    for(int x=wx;x<wx+ww;x++) for(int y=wy;y<wy+wh;y++){
        int c=x*N+y; int p=board[c];
        if(p>=0){ int seen=0; for(int i=0;i<nrem;i++) if(rem[i]==p){seen=1;break;}
            if(!seen){ rem[nrem++]=p; for(int t=0;t<7;t++) board[pc[p][t]]=-1; } }
    }
    int postcount=oldcount-nrem;
    count=postcount;
    int bestadd=-1;
    for(int m=0;m<3;m++){
        int add=refill(rx0,ry0,rx1,ry1,m);
        if(add>bestadd){ bestadd=add; memcpy(tmpboard,board,sizeof(board)); }
        memcpy(board,snap,sizeof(board)); count=postcount;
        for(int i=0;i<nrem;i++){ int p=rem[i]; for(int t=0;t<7;t++) board[pc[p][t]]=-1; }
    }
    memcpy(board,tmpboard,sizeof(board)); count=postcount+bestadd;
    return count-oldcount;
}

int bestboard[NC]; int bestcount=0;
int snap2buf[NC];

void savebest(const char*fn){
    FILE*f=fopen(fn,"w");
    static int seen[MAXP];
    memset(seen,0,sizeof(seen));
    for(int c=0;c<NC;c++){ int p=board[c]; if(p>=0&&!seen[p]){ seen[p]=1;
        for(int t=0;t<7;t++) fprintf(f,"%d %d ",pc[p][t]/N,pc[p][t]%N); fprintf(f,"\n"); } }
    fclose(f);
}
int main(int argc,char**argv){
    double TL=argc>1?atof(argv[1]):30.0;
    rs=argc>2?strtoull(argv[2],0,10):88172645463325252ULL;
    const char*seedf=argc>3?argv[3]:"seed.txt";
    buildshapes(); buildplacements();
    fprintf(stderr,"np=%d NS=%d\n",np,NS);
    clock_t t0=clock();
    loadseed(seedf);
    if(count==0) greedy_init();
    bestcount=count; memcpy(bestboard,board,sizeof(board)); savebest("sol_best2.txt");
    fprintf(stderr,"start=%d\n",count);
    double T=0.45;
    long long iters=0;
    int stall=0;
    while(1){
        double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
        if(el>TL) break;
        int ww=4+rnd()%9, wh=4+rnd()%9;
        int wx=rnd()%(N-ww+1), wy=rnd()%(N-wh+1);
        int d=do_move(wx,wy,ww,wh);
        iters++;
        if(d<0){
            // SA
            double pr=exp((double)d/T);
            if((double)(rnd()%100000)/100000.0 < pr){ /* accept: keep current board */ }
            else { memcpy(board,bestboard,sizeof(board)); count=bestcount; }
        }
        if(count>bestcount){ bestcount=count; memcpy(bestboard,board,sizeof(board)); stall=0;
            fprintf(stderr,"t=%.1f best=%d\n",el,bestcount); savebest("sol_best2.txt"); }
        else stall++;
        if(stall>200000){ memcpy(board,bestboard,sizeof(board)); count=bestcount; stall=0; T=T*0.7+0.05; if(T<0.08)T=0.08; }
    }
    fprintf(stderr,"final=%d iters=%lld\n",bestcount,iters);
    return 0;
}
