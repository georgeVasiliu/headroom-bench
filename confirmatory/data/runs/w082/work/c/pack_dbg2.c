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
static int (*pl)[PS];
static int *cstart, *clist;   /* CSR: placements covering cell */
static signed char *board;
static short *cnt;
static int *mark; static int stamp=0;
static int deadcount=0;
static int H;              /* hole budget */
static int holesUsed;
static int *chosen; static int nchosen;
static int *bestchosen; static int nbest; static int bestholes=1000;
static long long nodes=0, nodelimit=0;
static double tlimit=0; static clock_t t0;
static int found=0;

/* piece orientations */
int ori[8][PS][2];
int nori=0;

int normcmp(const void*a,const void*b){ return memcmp(a,b,PS*2*sizeof(int)); }

void genori(void){
    int P0[PS][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    int cand[8][PS][2]; int n=0;
    int cur[PS][2], tmp[PS][2];
    memcpy(cur,P0,sizeof cur);
    for(int r=0;r<4;r++){
        for(int x,y,i=0;i<PS;i++){x=cur[i][0];y=cur[i][1];tmp[i][0]=y;tmp[i][1]=-x;}
        memcpy(cur,tmp,sizeof cur);
        for(int m=0;m<2;m++){
            int q[PS][2];
            for(int i=0;i<PS;i++){q[i][0]= m? -cur[i][0]:cur[i][0]; q[i][1]=cur[i][1];}
            int mx=100,my=100;
            for(int i=0;i<PS;i++){if(q[i][0]<mx)mx=q[i][0]; if(q[i][1]<my)my=q[i][1];}
            for(int i=0;i<PS;i++){q[i][0]-=mx;q[i][1]-=my;}
            /* sort */
            for(int i=0;i<PS;i++)for(int j=i+1;j<PS;j++)
                if(q[j][0]<q[i][0]||(q[j][0]==q[i][0]&&q[j][1]<q[i][1])){
                    int a=q[i][0],b=q[i][1];q[i][0]=q[j][0];q[i][1]=q[j][1];q[j][0]=a;q[j][1]=b;}
            int dup=0;
            for(int k=0;k<n;k++) if(!memcmp(cand[k],q,PS*2*sizeof(int))) dup=1;
            if(!dup){ memcpy(cand[n],q,sizeof q); n++; }
        }
    }
    nori=n;
    for(int k=0;k<n;k++)for(int i=0;i<PS;i++){ori[k][i][0]=cand[k][i][0];ori[k][i][1]=cand[k][i][1];}
}

void genplace(void){
    int cap=20000; pl=malloc(sizeof(int)*PS*cap); int n=0;
    for(int k=0;k<nori;k++){
        int w=0,h=0;
        for(int i=0;i<PS;i++){if(ori[k][i][0]>w)w=ori[k][i][0]; if(ori[k][i][1]>h)h=ori[k][i][1];}
        for(int dx=0;dx+w<N;dx++)for(int dy=0;dy+h<N;dy++){
            for(int i=0;i<PS;i++) pl[n][i]=(ori[k][i][0]+dx)+(ori[k][i][1]+dy)*N;
            n++;
        }
    }
    nplace=n;
    int *deg=calloc(NC,sizeof(int));
    for(int j=0;j<nplace;j++)for(int i=0;i<PS;i++) deg[pl[j][i]]++;
    cstart=malloc(sizeof(int)*(NC+1)); cstart[0]=0;
    for(int c=0;c<NC;c++) cstart[c+1]=cstart[c]+deg[c];
    clist=malloc(sizeof(int)*cstart[NC]);
    int *fill=calloc(NC,sizeof(int));
    for(int j=0;j<nplace;j++)for(int i=0;i<PS;i++){int c=pl[j][i]; clist[cstart[c]+fill[c]++]=j;}
    free(deg);free(fill);
}

void initst(void){
    for(int c=0;c<NC;c++){board[c]=-1;cnt[c]=cstart[c+1]-cstart[c];}
    deadcount=0; for(int c=0;c<NC;c++) if(cnt[c]==0) deadcount++;
    stamp=0; memset(mark,0,sizeof(int)*nplace);
}

int put(int p){
    int stamp2=++stamp;
    for(int i=0;i<PS;i++) board[pl[p][i]]=1;
    int touched[4096]; int nt=0;
    for(int i=0;i<PS;i++){
        int c=pl[p][i];
        for(int t=cstart[c];t<cstart[c+1];t++){
            int q=clist[t];
            if(mark[q]==stamp2) continue;
            mark[q]=stamp2;
            for(int d=0;d<PS;d++){
                int cell=pl[q][d];
                cnt[cell]--;
                if(cnt[cell]==0 && board[cell]==-1){ deadcount++; if(nt<4096) touched[nt++]=cell; }
            }
        }
    }
    return nt;
}

void undo(int p,int nt,int*touched){
    int stamp2=++stamp;
    for(int i=0;i<PS;i++){
        int c=pl[p][i];
        for(int t=cstart[c];t<cstart[c+1];t++){
            int q=clist[t];
            if(mark[q]==stamp2) continue;
            mark[q]=stamp2;
            for(int d=0;d<PS;d++){
                int cell=pl[q][d];
                if(cnt[cell]==0 && board[cell]==-1) deadcount--;
                cnt[cell]++;
            }
        }
    }
    for(int i=0;i<PS;i++) board[pl[p][i]]=-1;
}

int dfs(int pos){
    nodes++;
    if((nodes&0x3FFFF)==0){
        if(nodelimit && nodes>nodelimit) return 0;
        if(tlimit>0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tlimit) return 0;
    }
    while(pos<NC && board[pos]!=-1) pos++;
    if(pos>=NC){
        if(holesUsed<bestholes){bestholes=holesUsed;nbest=nchosen;memcpy(bestchosen,chosen,sizeof(int)*nchosen);
            /* emit */
            FILE*f=fopen("/work/best.txt","w");
            for(int i=0;i<nchosen;i++){int p=chosen[i];for(int d=0;d<PS;d++){int c=pl[p][d];fprintf(f,"%d %d ",c%N,c/N);}fprintf(f,"\n");}
            fclose(f);
            fprintf(stderr,"solution holes=%d pieces=%d nodes=%lld\n",bestholes,nchosen,nodes);
        }
        found=1;
        return 1;
    }
    if(deadcount>H-holesUsed) return 0;
    /* try placements covering pos */
    for(int t=cstart[pos];t<cstart[pos+1];t++){
        int q=clist[t];
        int ok=1;
        for(int i=0;i<PS;i++) if(board[pl[q][i]]!=-1){ok=0;break;}
        if(!ok) continue;
        int touched[4096]; int nt=put(q);
        fprintf(stderr,"place %d -> dead=%d holes=%d\n",q,deadcount,holesUsed);
        chosen[nchosen++]=q;
        if(deadcount<=H-holesUsed){ if(dfs(pos+1)){ if(bestholes==0) return 1; } }
        nchosen--;
        undo(q,nt,touched);
    }
    /* leave pos as a hole */
    if(holesUsed<H){
        holesUsed++;
        if(dfs(pos+1)){ if(bestholes==0) return 1; }
        holesUsed--;
    }
    return 0;
}

int main(int argc,char**argv){
    H = argc>1?atoi(argv[1]):4;
    tlimit = argc>2?atof(argv[2]):30.0;
    nodelimit = argc>3?atoll(argv[3]):0;
    genori(); genplace();
    fprintf(stderr,"nori=%d nplace=%d\n",nori,nplace);
    board=malloc(NC); cnt=malloc(sizeof(short)*NC); mark=calloc(nplace,sizeof(int));
    chosen=malloc(sizeof(int)*400); bestchosen=malloc(sizeof(int)*400);
    initst();
    fprintf(stderr,"cnt[0]=%d cnt[1]=%d dead=%d nplace=%d\n",cnt[0],cnt[1],deadcount,nplace);
    t0=clock();
    dfs(0);
    fprintf(stderr,"done nodes=%lld bestholes=%d nbest=%d\n",nodes,bestholes,nbest);
    return 0;
}
