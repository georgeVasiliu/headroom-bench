#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAXW 64
#define MAXH 64
int W,H,N;
int orients[8][7][2], nor;
int place[400000][7];
int nplace;
int cellplace[MAXW*MAXH][200];
int ncellplace[MAXW*MAXH];
unsigned char used[MAXW*MAXH];
int cur[4000], ncur, nsol, solplace[4000];
int nodes, maxnodes;

void canon(int c[7][2]){
    int mx=99,my=99,i;
    for(i=0;i<7;i++){ if(c[i][0]<mx)mx=c[i][0]; if(c[i][1]<my)my=c[i][1]; }
    for(i=0;i<7;i++){ c[i][0]-=mx; c[i][1]-=my; }
    for(int a=0;a<7;a++)for(int b=a+1;b<7;b++) if(c[b][0]<c[a][0]||(c[b][0]==c[a][0]&&c[b][1]<c[a][1])){int t=c[a][0];c[a][0]=c[b][0];c[b][0]=t;t=c[a][1];c[a][1]=c[b][1];c[b][1]=t;}
}
void genorients(){
    int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    int cand[8][7][2]; int nc=0; int c[7][2],i,j,t;
    for(i=0;i<7;i++){c[i][0]=base[i][0];c[i][1]=base[i][1];}
    for(t=0;t<4;t++){
        if(t>0){ for(i=0;i<7;i++){int x=c[i][0],y=c[i][1]; c[i][0]=y; c[i][1]=-x;} }
        for(j=0;j<2;j++){
            int d[7][2];
            for(i=0;i<7;i++){ d[i][0]= j? -c[i][0]:c[i][0]; d[i][1]=c[i][1]; }
            canon(d);
            for(i=0;i<nc;i++) if(memcmp(cand[i],d,sizeof(d))==0) break;
            if(i==nc){ memcpy(cand[nc],d,sizeof(d)); nc++; }
        }
    }
    nor=nc; memcpy(orients,cand,sizeof(cand));
}
void build(){
    nplace=0; N=W*H;
    for(int o=0;o<nor;o++){
        for(int dx=0;dx<W;dx++)for(int dy=0;dy<H;dy++){
            int ok=1;
            for(int i=0;i<7;i++){ int x=(orients[o][i][0]+dx)%W, y=(orients[o][i][1]+dy)%H; place[nplace][i]=y*W+x; }
            /* dedupe check */
            for(int i=0;i<7&&ok;i++)for(int j=i+1;j<7;j++) if(place[nplace][i]==place[nplace][j]) ok=0;
            if(ok) nplace++;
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
        int cnt=0; int *cl=cellplace[c]; int m=ncellplace[c];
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
    maxnodes = argc>1?atoi(argv[1]):2000000;
    int wh[][2]={{7,7},{7,14},{14,14},{7,8},{7,9},{7,10},{7,11},{7,12},{7,13},{21,21},{4,7},{5,7},{6,7},{8,14},{9,14},{10,14},{11,14},{12,14},{13,14},{3,7}};
    int nt=sizeof(wh)/sizeof(wh[0]);
    for(int t=0;t<nt;t++){
        W=wh[t][0];H=wh[t][1];
        if((W*H)%7) { printf("torus %dx%d area %d not mult of 7\n",W,H,W*H); continue; }
        build();
        memset(used,0,sizeof(used)); ncur=0; nodes=0;
        int r=rec(W*H);
        printf("TORUS %dx%d np %d -> %s nodes %d\n",W,H,nplace, r==1?"TILED":(r==0?"NO":"LIMIT"),nodes);
        fflush(stdout);
    }
    return 0;
}
