#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 47
#define NC (N*N)
static int PX[7]={0,0,0,0,1,2,2};
static int PY[7]={0,1,2,3,1,0,1};

int shapes[8][7][2]; int nshapes=0;
int nrm[8][7][2];
void normsh(int s[7][2], int out[7][2]){
    int mx=100,my=100;
    for(int i=0;i<7;i++){if(s[i][0]<mx)mx=s[i][0]; if(s[i][1]<my)my=s[i][1];}
    for(int i=0;i<7;i++){out[i][0]=s[i][0]-mx; out[i][1]=s[i][1]-my;}
    // sort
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

typedef struct { int cells[7]; } Pl;
Pl pl[40000]; int npl=0;
int *bycell[NC]; int bc_n[NC]; int bc_cap[NC];

unsigned char used[NC];
int sol[400]; int holes[8]; int nholes=0;
long long nodes=0, limit=0;
int found=0;
int order[NC]; // random cell order? we use row-major scan but offset

// random shuffle of placement lists
unsigned int rngstate=12345;
unsigned int rnd(){ rngstate^=rngstate<<13; rngstate^=rngstate>>17; rngstate^=rngstate<<5; return rngstate;}

int depthmax=0;
int dfs(int holesLeft,int depth){
    if(depth>depthmax)depthmax=depth;
    int i=0; while(i<NC && used[i]) i++;
    if(i==NC) return 1;
    if(++nodes>limit) return -1;
    if(holesLeft>0){
        used[i]=2; holes[nholes++]=i;
        int r=dfs(holesLeft-1,depth);
        if(r) return r;
        nholes--; used[i]=0;
        if(r<0) return -1;
    }
    int *lst=bycell[i]; int n=bc_n[i];
    for(int t=0;t<n;t++){
        int p=lst[t];
        Pl *q=&pl[p];
        int ok=1;
        for(int k=0;k<7;k++) if(used[q->cells[k]]){ok=0;break;}
        if(!ok) continue;
        for(int k=0;k<7;k++) used[q->cells[k]]=1;
        sol[depth]=p;
        int r=dfs(holesLeft,depth+1);
        if(r) return r;
        for(int k=0;k<7;k++) used[q->cells[k]]=0;
        if(r<0) return -1;
    }
    return 0;
}

void saveres(const char*fn){
    FILE*f=fopen(fn,"w");
    for(int d=0;d<315;d++){Pl*q=&pl[sol[d]];
        for(int k=0;k<7;k++) fprintf(f,"%d %d ",q->cells[k]%N,q->cells[k]/N);
        fprintf(f,"\n");}
    fclose(f);
}

int main(int argc,char**argv){
    genshapes();
    printf("nshapes=%d\n",nshapes);
    for(int s=0;s<nshapes;s++){
        int w=0,h=0; for(int k=0;k<7;k++){if(nrm[s][k][0]>w)w=nrm[s][k][0]; if(nrm[s][k][1]>h)h=nrm[s][k][1];}
        w++;h++;
        for(int oy=0;oy+h<=N;oy++)for(int ox=0;ox+w<=N;ox++){
            Pl *q=&pl[npl];
            for(int k=0;k<7;k++) q->cells[k]=(nrm[s][k][1]+oy)*N+(nrm[s][k][0]+ox);
            npl++;
        }
    }
    printf("npl=%d\n",npl);
    for(int i=0;i<NC;i++){bc_n[i]=0;bc_cap[i]=16;bycell[i]=malloc(sizeof(int)*16);}
    for(int p=0;p<npl;p++){
        int first=NC; for(int k=0;k<7;k++) if(pl[p].cells[k]<first) first=pl[p].cells[k];
        for(int k=0;k<7;k++){
            int c=pl[p].cells[k];
            if(bc_n[c]==bc_cap[c]){bc_cap[c]*=2;bycell[c]=realloc(bycell[c],sizeof(int)*bc_cap[c]);}
            bycell[c][bc_n[c]++]=p;
        }
    }
    // shuffle each list
    for(int i=0;i<NC;i++)for(int a=bc_n[i]-1;a>0;a--){int b=rnd()%(a+1);int t=bycell[i][a];bycell[i][a]=bycell[i][b];bycell[i][b]=t;}
    long long total=0;
    for(int trial=0;trial<200;trial++){
        memset(used,0,sizeof(used)); nholes=0; nodes=0; depthmax=0;
        limit=2000000;
        rngstate=trial*2654435761u+1;
        for(int i=0;i<NC;i++)for(int a=bc_n[i]-1;a>0;a--){int b=rnd()%(a+1);int t=bycell[i][a];bycell[i][a]=bycell[i][b];bycell[i][b]=t;}
        int r=dfs(4,0);
        total+=nodes;
        printf("trial %d r=%d nodes=%lld depthmax=%d\n",trial,r,nodes,depthmax);
        if(r==1){ saveres("/work/best.txt"); printf("FOUND\n"); break;}
    }
    return 0;
}
