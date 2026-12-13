#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define MAXN 9
int n;
int L[MAXN][MAXN];
int pos[MAXN][MAXN];
int best=-1;
int bestL[MAXN][MAXN];
long nodes=0, leaves=0;
int usedc[MAXN][MAXN];
static inline int tcnt(int a,int b){
    int c=0;
    for(int s=0;s<n;s++){int t=L[b][pos[a][s]]; if(t>s && L[b][pos[a][t]]==s)c++;}
    return c;
}
void rec(int k,int cur);
void fillrow(int k,int cur,int c,int*useds,int*p){
    if(c==n){
        for(int j=0;j<n;j++) L[k][j]=p[j];
        for(int j=0;j<n;j++) pos[k][p[j]]=j;
        int add=0;
        for(int r=0;r<k;r++) add+=tcnt(r,k);
        rec(k+1,cur+add);
        return;
    }
    for(int s=0;s<n;s++){
        if(useds[s]||usedc[c][s]) continue;
        useds[s]=1; usedc[c][s]=1; p[c]=s;
        fillrow(k,cur,c+1,useds,p);
        useds[s]=0; usedc[c][s]=0;
    }
}
void rec(int k,int cur){
    if(k==n){ leaves++; if(cur>best){best=cur; memcpy(bestL,L,sizeof(L)); printf("new best %d (nodes %ld)\n",best,nodes); fflush(stdout);} return;}
    nodes++;
    if(cur + (n*(n-1)/2 - k*(k-1)/2)*(n/2) <= best) return;
    int useds[MAXN], p[MAXN];
    memset(useds,0,sizeof(useds));
    usedc[0][k]=1;
    p[0]=k; useds[k]=1;
    fillrow(k,cur,1,useds,p);
    usedc[0][k]=0;
}
int main(int argc,char**argv){
    n=argc>1?atoi(argv[1]):6;
    memset(usedc,0,sizeof(usedc));
    for(int j=0;j<n;j++){L[0][j]=j;pos[0][j]=j;usedc[j][j]=1;}
    for(int i=0;i<n;i++){L[i][0]=i;pos[i][i]=0;}
    rec(1,0);
    printf("n=%d best=%d nodes=%ld leaves=%ld\n",n,best,nodes,leaves);
    for(int i=0;i<n;i++){for(int j=0;j<n;j++)printf("%d ",bestL[i][j]);printf("\n");}
    return 0;
}
