#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXW 64
#define MAXH 64

int W,H,N;
int orients[8][7][2];
int nor;
int place[200000][7];   /* cell indices */
int nplace;
int cellplace[MAXW*MAXH][400]; /* placements covering each cell */
int ncellplace[MAXW*MAXH];
unsigned char used[MAXW*MAXH];
int cur[4000], ncur;
int nodes, maxnodes;
int solplace[4000], nsol;
int found;

void norm(int c[7][2]){
    int mx=99,my=99,i;
    for(i=0;i<7;i++){ if(c[i][0]<mx)mx=c[i][0]; if(c[i][1]<my)my=c[i][1]; }
    for(i=0;i<7;i++){ c[i][0]-=mx; c[i][1]-=my; }
}
int cmp2(const void*a,const void*b){ int*x=(int*)a,*y=(int*)b; if(x[0]!=y[0])return x[0]-y[0]; return x[1]-y[1]; }
void canon(int c[7][2]){ norm(c); qsort(c,7,2*sizeof(int),cmp2); }

void genorients(){
    int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    int cand[8][7][2]; int nc=0;
    int c[7][2]; int i,j,t;
    for(i=0;i<7;i++){c[i][0]=base[i][0];c[i][1]=base[i][1];}
    for(t=0;t<4;t++){
        /* rotate */
        if(t>0){ for(i=0;i<7;i++){int x=c[i][0],y=c[i][1]; c[i][0]=y; c[i][1]=-x;} }
        for(j=0;j<2;j++){
            int d[7][2];
            for(i=0;i<7;i++){ d[i][0]= j? -c[i][0]:c[i][0]; d[i][1]=c[i][1]; }
            canon(d);
            for(i=0;i<nc;i++){ if(memcmp(cand[i],d,sizeof(d))==0) break; }
            if(i==nc){ memcpy(cand[nc],d,sizeof(d)); nc++; }
        }
    }
    nor=nc;
    memcpy(orients,cand,sizeof(cand));
}

void build(){
    nplace=0; N=W*H;
    for(int o=0;o<nor;o++){
        int w=0,h=0;
        for(int i=0;i<7;i++){ if(orients[o][i][0]>w)w=orients[o][i][0]; if(orients[o][i][1]>h)h=orients[o][i][1]; }
        for(int dx=0;dx+w<W;dx++)for(int dy=0;dy+h<H;dy++){
            for(int i=0;i<7;i++) place[nplace][i]= (orients[o][i][1]+dy)*W + orients[o][i][0]+dx;
            nplace++;
        }
    }
    memset(ncellplace,0,sizeof(ncellplace));
    for(int p=0;p<nplace;p++) for(int i=0;i<7;i++){ int c=place[p][i]; cellplace[c][ncellplace[c]++]=p; }
}

int rec(int rem){
    if(rem==0){ nsol=ncur; memcpy(solplace,cur,sizeof(int)*ncur); return 1; }
    if(nodes++>maxnodes) return -1;
    int best=-1,bn=1<<30;
    for(int c=0;c<N;c++){
        if(used[c]) continue;
        int cnt=0;
        int *cl=cellplace[c]; int m=ncellplace[c];
        for(int k=0;k<m;k++){ int p=cl[k]; int ok=1; for(int i=0;i<7;i++) if(used[place[p][i]]){ok=0;break;} if(ok)cnt++; }
        if(cnt==0) return 0;
        if(cnt<bn){ bn=cnt; best=c; if(cnt==1)break; }
    }
    int *cl=cellplace[best]; int m=ncellplace[best];
    for(int k=0;k<m;k++){
        int p=cl[k]; int ok=1; for(int i=0;i<7;i++) if(used[place[p][i]]){ok=0;break;}
        if(!ok) continue;
        for(int i=0;i<7;i++) used[place[p][i]]=1;
        cur[ncur++]=p;
        int r=rec(rem-7);
        if(r==1) return 1;
        ncur--;
        for(int i=0;i<7;i++) used[place[p][i]]=0;
        if(r==-1) return -1;
    }
    return 0;
}

int main(int argc,char**argv){
    genorients();
    printf("norients %d\n",nor);
    maxnodes = argc>1?atoi(argv[1]):2000000;
    int wh[][2]={{7,7},{4,7},{5,7},{6,7},{7,8},{7,9},{7,10},{7,11},{7,12},{7,13},{7,14},{10,14},{11,14},{13,14},{14,14},{21,21},{3,7},{8,14},{9,14},{12,14}};
    int nt=sizeof(wh)/sizeof(wh[0]);
    for(int t=0;t<nt;t++){
        W=wh[t][0];H=wh[t][1];
        build();
        memset(used,0,sizeof(used)); ncur=0; nodes=0;
        int r=rec(W*H);
        printf("%dx%d area %d np %d -> %s nodes %d\n",W,H,W*H,nplace, r==1?"TILED":(r==0?"NO":"LIMIT"),nodes);
        fflush(stdout);
        if(r==1){ printf("  sol pieces %d\n",nsol); }
    }
    return 0;
}
