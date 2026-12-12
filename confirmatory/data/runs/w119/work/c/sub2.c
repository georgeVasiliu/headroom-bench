#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int PX[7]={0,0,0,0,1,2,2};
static int PY[7]={0,1,2,3,1,0,1};
int nrm[8][7][2]; int nshapes=0;
void normsh(int s[7][2], int out[7][2]){
    int mx=100,my=100;
    for(int i=0;i<7;i++){if(s[i][0]<mx)mx=s[i][0]; if(s[i][1]<my)my=s[i][1];}
    for(int i=0;i<7;i++){out[i][0]=s[i][0]-mx; out[i][1]=s[i][1]-my;}
    for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){
        if(out[j][0]<out[i][0]||(out[j][0]==out[i][0]&&out[j][1]<out[i][1])){
            int a=out[i][0],b=out[i][1]; out[i][0]=out[j][0];out[i][1]=out[j][1];out[j][0]=a;out[j][1]=b;}
    }
}
int eq(int a[7][2],int b[7][2]){for(int i=0;i<7;i++)if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1])return 0;return 1;}
void genshapes(){
    int cur[7][2], tmp[7][2], t2[7][2], out[7][2];
    for(int i=0;i<7;i++){cur[i][0]=PX[i];cur[i][1]=PY[i];}
    for(int r=0;r<4;r++){
        for(int i=0;i<7;i++){tmp[i][0]=cur[i][1];tmp[i][1]=-cur[i][0];}
        memcpy(cur,tmp,sizeof(tmp));
        normsh(cur,out); int f=0;
        for(int k=0;k<nshapes;k++)if(eq(nrm[k],out)){f=1;break;}
        if(!f){memcpy(nrm[nshapes],out,sizeof(out));nshapes++;}
        for(int i=0;i<7;i++){t2[i][0]=-cur[i][0];t2[i][1]=cur[i][1];}
        normsh(t2,out); f=0;
        for(int k=0;k<nshapes;k++)if(eq(nrm[k],out)){f=1;break;}
        if(!f){memcpy(nrm[nshapes],out,sizeof(out));nshapes++;}
    }
}
typedef struct{int cells[7];}Pl;
Pl pl[40000]; int npl=0;
int W,H;
unsigned char used[4000];
int lst[4000][20]; int ln[4000];
long long nodes,nodeLimit;
int bestplaced=0;
int bestsol[600]; int nbestsol=0;
int stk[600]; int nstk=0;
void dfs(int startIdx,int placed,int freecnt){
    if(placed + freecnt/7 <= bestplaced) return;
    if(++nodes>nodeLimit) return;
    int i=startIdx; while(i<W*H&&used[i]) i++;
    if(i>=W*H){ if(placed>bestplaced){bestplaced=placed;nbestsol=nstk;memcpy(bestsol,stk,sizeof(int)*nstk);} return; }
    for(int t=0;t<ln[i];t++){
        Pl*q=&pl[lst[i][t]];
        int ok=1; for(int k=0;k<7;k++) if(used[q->cells[k]]){ok=0;break;}
        if(!ok) continue;
        for(int k=0;k<7;k++) used[q->cells[k]]=1;
        stk[nstk++]=lst[i][t];
        dfs(i+1,placed+1,freecnt-7);
        nstk--;
        for(int k=0;k<7;k++) used[q->cells[k]]=0;
        if(nodes>nodeLimit) return;
    }
    used[i]=2;
    dfs(i+1,placed,freecnt-1);
    used[i]=0;
}
int main(int argc,char**argv){
    genshapes();
    W=atoi(argv[1]); H=atoi(argv[2]);
    nodeLimit=argc>3?atoll(argv[3]):5000000;
    if(argc>4) bestplaced=atoi(argv[4]);
    for(int s=0;s<nshapes;s++){
        int w=0,h=0; for(int k=0;k<7;k++){if(nrm[s][k][0]>w)w=nrm[s][k][0]; if(nrm[s][k][1]>h)h=nrm[s][k][1];}
        w++;h++;
        for(int oy=0;oy+h<=H;oy++)for(int ox=0;ox+w<=W;ox++){
            Pl*q=&pl[npl];
            for(int k=0;k<7;k++) q->cells[k]=(nrm[s][k][1]+oy)*W+(nrm[s][k][0]+ox);
            int first=4000; for(int k=0;k<7;k++) if(q->cells[k]<first) first=q->cells[k];
            lst[first][ln[first]++]=npl;
            npl++;
        }
    }
    memset(used,0,sizeof(used));
    nodes=0;
    dfs(0,0,W*H);
    printf("W=%d H=%d best=%d nodes=%lld\n",W,H,bestplaced,nodes);
    FILE*f=fopen("/work/c/strip.txt","w");
    for(int d=0;d<nbestsol;d++){Pl*q=&pl[bestsol[d]]; for(int k=0;k<7;k++) fprintf(f,"%d %d ",q->cells[k]%W,q->cells[k]/W); fprintf(f,"\n");}
    fclose(f);
    return 0;
}
