#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 47
#define NC (N*N)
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
typedef struct { int cells[7]; } Pl;
Pl pl[40000]; int npl=0;
int *bycell[NC]; int bc_n[NC]; int bc_cap[NC];
unsigned char used[NC];
int sol[400]; int nsol=0;
unsigned int rngstate=1;
unsigned int rnd(){ rngstate^=rngstate<<13; rngstate^=rngstate>>17; rngstate^=rngstate<<5; return rngstate;}
double frnd(){ return (rnd()&0xffffff)/16777216.0; }
int main(int argc,char**argv){
    genshapes();
    for(int s=0;s<nshapes;s++){
        int w=0,h=0; for(int k=0;k<7;k++){if(nrm[s][k][0]>w)w=nrm[s][k][0]; if(nrm[s][k][1]>h)h=nrm[s][k][1];}
        w++;h++;
        for(int oy=0;oy+h<=N;oy++)for(int ox=0;ox+w<=N;ox++){
            Pl *q=&pl[npl];
            for(int k=0;k<7;k++) q->cells[k]=(nrm[s][k][1]+oy)*N+(nrm[s][k][0]+ox);
            npl++;
        }
    }
    for(int i=0;i<NC;i++){bc_n[i]=0;bc_cap[i]=16;bycell[i]=malloc(sizeof(int)*16);}
    for(int p=0;p<npl;p++){
        int first=NC; for(int k=0;k<7;k++) if(pl[p].cells[k]<first) first=pl[p].cells[k];
        int c=first;
        if(bc_n[c]==bc_cap[c]){bc_cap[c]*=2;bycell[c]=realloc(bycell[c],sizeof(int)*bc_cap[c]);}
        bycell[c][bc_n[c]++]=p;
    }
    int best=0;
    double W1=1.0, W2=0.02;
    for(int trial=0;trial<300;trial++){
        rngstate=trial*2654435761u+12345;
        W1=0.5+frnd()*2.0; W2=frnd()*0.1;
        memset(used,0,sizeof(used)); nsol=0; int holes=0;
        for(int i=0;i<NC;i++){
            if(used[i]) continue;
            // find best placement covering i
            int bi=-1; double bs=-1e18;
            int *lst=bycell[i];
            for(int t=0;t<bc_n[i];t++){
                int p=lst[t]; Pl*q=&pl[p];
                int ok=1; for(int k=0;k<7;k++) if(used[q->cells[k]]){ok=0;break;}
                if(!ok) continue;
                // score: contacts
                int cont=0; int maxc=0;
                for(int k=0;k<7;k++){
                    int c=q->cells[k]; int x=c%N,y=c/N;
                    if(x==0||used[c-1])cont++;
                    if(x==N-1||used[c+1])cont++;
                    if(y==0||used[c-N])cont++;
                    if(y==N-1||used[c+N])cont++;
                    if(c>maxc)maxc=c;
                }
                double s=W1*cont - W2*maxc + frnd()*0.5;
                if(s>bs){bs=s;bi=p;}
            }
            if(bi<0){ used[i]=2; holes++; continue; }
            Pl*q=&pl[bi];
            for(int k=0;k<7;k++) used[q->cells[k]]=1;
            sol[nsol++]=bi;
        }
        if(nsol>best){best=nsol; printf("trial %d pieces=%d holes=%d\n",trial,nsol,holes); fflush(stdout);
            FILE*f=fopen("/work/c/best_greedy.txt","w");
            for(int d=0;d<nsol;d++){Pl*q=&pl[sol[d]]; for(int k=0;k<7;k++)fprintf(f,"%d %d ",q->cells[k]%N,q->cells[k]/N); fprintf(f,"\n");}
            fclose(f);}
    }
    printf("best=%d\n",best);
    return 0;
}
