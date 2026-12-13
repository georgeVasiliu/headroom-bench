#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#ifndef N
#define N 47
#endif
#define NC (N*N)
#define PS 7
static int nplace;
static int *pl;
static int *cstart,*clist;
static signed char *board;
static short *cnt;
static signed char *alive;
static int deadcount=0;
static int H,holesUsed;
static int *chosen,*bestchosen; static int nchosen,nbest; static int bestholes=1000000;
static long long nodes=0,nodelimit=0;
static double tlimit=0; static clock_t t0; static int timedout=0;
#define CELL(p,i) pl[(p)*PS+(i)]
static int ori[8][PS][2]; static int nori=0;
static int *kstack; static int kpush=0;

static void genori(void){
    int P0[PS][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    static int cand[8][PS][2]; int n=0; int cur[PS][2],tmp[PS][2];
    memcpy(cur,P0,sizeof cur);
    for(int r=0;r<4;r++){
        for(int i=0;i<PS;i++){int x=cur[i][0],y=cur[i][1];tmp[i][0]=y;tmp[i][1]=-x;}
        memcpy(cur,tmp,sizeof cur);
        for(int m=0;m<2;m++){
            int q[PS][2];
            for(int i=0;i<PS;i++){q[i][0]=m?-cur[i][0]:cur[i][0];q[i][1]=cur[i][1];}
            int mx=1<<30,my=1<<30;
            for(int i=0;i<PS;i++){if(q[i][0]<mx)mx=q[i][0];if(q[i][1]<my)my=q[i][1];}
            for(int i=0;i<PS;i++){q[i][0]-=mx;q[i][1]-=my;}
            for(int i=0;i<PS;i++)for(int j=i+1;j<PS;j++)
                if(q[j][0]<q[i][0]||(q[j][0]==q[i][0]&&q[j][1]<q[i][1])){int a=q[i][0],b=q[i][1];q[i][0]=q[j][0];q[i][1]=q[j][1];q[j][0]=a;q[j][1]=b;}
            int dup=0;
            for(int k=0;k<n;k++){int same=1;for(int i=0;i<PS;i++)if(cand[k][i][0]!=q[i][0]||cand[k][i][1]!=q[i][1])same=0;if(same)dup=1;}
            if(!dup){for(int i=0;i<PS;i++){cand[n][i][0]=q[i][0];cand[n][i][1]=q[i][1];}n++;}
        }
    }
    nori=n; memcpy(ori,cand,sizeof ori);
}
static void genplace(void){
    int cap=8*N*N+100;
    pl=malloc(sizeof(int)*PS*cap); int n=0;
    for(int k=0;k<nori;k++){
        int w=0,h=0;
        for(int i=0;i<PS;i++){if(ori[k][i][0]>w)w=ori[k][i][0];if(ori[k][i][1]>h)h=ori[k][i][1];}
        for(int dx=0;dx+w<N;dx++)for(int dy=0;dy+h<N;dy++){
            for(int i=0;i<PS;i++) pl[n*PS+i]=(ori[k][i][0]+dx)+(ori[k][i][1]+dy)*N;
            n++;
        }
    }
    nplace=n;
    int *deg=calloc(NC,sizeof(int));
    for(int j=0;j<nplace;j++)for(int i=0;i<PS;i++)deg[CELL(j,i)]++;
    cstart=malloc(sizeof(int)*(NC+1)); cstart[0]=0;
    for(int c=0;c<NC;c++)cstart[c+1]=cstart[c]+deg[c];
    clist=malloc(sizeof(int)*cstart[NC]);
    int *fill=calloc(NC,sizeof(int));
    for(int j=0;j<nplace;j++)for(int i=0;i<PS;i++){int c=CELL(j,i);clist[cstart[c]+fill[c]++]=j;}
    free(deg);free(fill);
}
static void initst(void){
    for(int c=0;c<NC;c++){board[c]=-1;cnt[c]=cstart[c+1]-cstart[c];}
    deadcount=0; for(int c=0;c<NC;c++)if(cnt[c]==0)deadcount++;
    memset(alive,1,nplace); kpush=0;
}
static int put(int p){
    int ndead=0;
    for(int i=0;i<PS;i++)board[CELL(p,i)]=1;
    for(int i=0;i<PS;i++){
        int c=CELL(p,i);
        for(int t=cstart[c];t<cstart[c+1];t++){
            int q=clist[t];
            if(!alive[q])continue;
            alive[q]=0; kstack[kpush++]=q;
            for(int d=0;d<PS;d++){
                int cell=CELL(q,d);
                if(--cnt[cell]==0 && board[cell]==-1){deadcount++;ndead++;}
            }
        }
    }
    return ndead;
}
static void undo(int p,int sp,int ndead){
    for(int t=kpush-1;t>=sp;t--){
        int q=kstack[t]; alive[q]=1;
        for(int d=0;d<PS;d++) cnt[CELL(q,d)]++;
    }
    kpush=sp; deadcount-=ndead;
    for(int i=0;i<PS;i++)board[CELL(p,i)]=-1;
}
static void emit(void){
    FILE*f=fopen("/work/best.txt","w");
    for(int i=0;i<nchosen;i++){int p=chosen[i];for(int d=0;d<PS;d++){int c=CELL(p,d);fprintf(f,"%d %d ",c%N,c/N);}fprintf(f,"\n");}
    fclose(f);
}
static int dfs(int pos){
    nodes++;
    if((nodes&0xFFFF)==0){
        if(nodelimit&&nodes>nodelimit){timedout=1;return 0;}
        if(tlimit>0&&(double)(clock()-t0)/CLOCKS_PER_SEC>tlimit){timedout=1;return 0;}
    }
    while(pos<NC&&board[pos]!=-1)pos++;
    if(pos>=NC){
        if(holesUsed<bestholes){bestholes=holesUsed;nbest=nchosen;memcpy(bestchosen,chosen,sizeof(int)*nchosen);emit();
            fprintf(stderr,"[holes=%d pieces=%d nodes=%lld t=%.1f]\n",bestholes,nchosen,nodes,(double)(clock()-t0)/CLOCKS_PER_SEC);}
        return 1;
    }
    if(deadcount>H-holesUsed)return 0;
    for(int t=cstart[pos];t<cstart[pos+1];t++){
        int q=clist[t];
        if(!alive[q])continue;
        int sp=kpush;
        int nd=put(q);
        chosen[nchosen++]=q;
        if(deadcount<=H-holesUsed)dfs(pos+1);
        nchosen--;
        undo(q,sp,nd);
        if(bestholes==0)return 1;
        if(timedout)return 0;
    }
    if(holesUsed<H){
        holesUsed++;
        dfs(pos+1);
        holesUsed--;
        if(bestholes==0)return 1;
        if(timedout)return 0;
    }
    return 0;
}
int main(int argc,char**argv){
    H=argc>1?atoi(argv[1]):4;
    tlimit=argc>2?atof(argv[2]):30.0;
    nodelimit=argc>3?atoll(argv[3]):0;
    genori();genplace();
    fprintf(stderr,"N=%d nori=%d nplace=%d\n",N,nori,nplace);
    board=malloc(NC);cnt=malloc(sizeof(short)*NC);alive=malloc(nplace);
    chosen=malloc(sizeof(int)*(NC/7+10));bestchosen=malloc(sizeof(int)*(NC/7+10));
    kstack=malloc(sizeof(int)*(nplace+10));
    initst();
    t0=clock();
    dfs(0);
    fprintf(stderr,"done nodes=%lld bestholes=%d nbest=%d t=%.1f\n",nodes,bestholes,nbest,(double)(clock()-t0)/CLOCKS_PER_SEC);
    return 0;
}
