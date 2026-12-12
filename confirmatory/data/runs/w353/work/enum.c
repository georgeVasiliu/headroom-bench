#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define MAXN 9
int n;
int L[MAXN][MAXN];
int pos[MAXN][MAXN];
int best=-1;
int bestL[MAXN][MAXN];
long nodes=0;
int usedc[MAXN][MAXN];
int useds[MAXN];
int p[MAXN];
int tcnt(int a,int b){
    int c=0;
    for(int s=0;s<n;s++){int t=L[b][pos[a][s]]; if(t>s && L[b][pos[a][t]]==s)c++;}
    return c;
}
void rec(int k,int cur);
void fillrow(int k,int cur,int c){
    if(c==n){
        for(int j=0;j<n;j++) L[k][j]=p[j];
        for(int j=0;j<n;j++) pos[k][p[j]]=j;
        int add=0;
        for(int r=0;r<k;r++) add+=tcnt(r,k);
        rec(k+1,cur+add);
        for(int j=0;j<n;j++) usedc[j][p[j]]=0;
        return;
    }
    for(int s=0;s<n;s++){
        if(useds[s]||usedc[c][s]) continue;
        useds[s]=1; usedc[c][s]=1; p[c]=s;
        fillrow(k,cur,c+1);
        useds[s]=0; usedc[c][s]=0;
    }
}
void rec(int k,int cur){
    nodes++;
    if(k==n){ if(cur>best){best=cur; memcpy(bestL,L,sizeof(L)); printf("new best %d (nodes %ld)\n",best,nodes); fflush(stdout);} return;}
    if(cur + (n*(n-1)/2 - k*(k-1)/2)*(n/2) <= best) return;
    // usedc currently holds usage of rows 0..k-1 (maintained by caller)
    memset(useds,0,sizeof(useds));
    p[0]=k; useds[k]=1;
    // set usedc for col0
    fillrow(k,cur,1);
}
int main(int argc,char**argv){
    n=argc>1?atoi(argv[1]):6;
    memset(usedc,0,sizeof(usedc));
    for(int j=0;j<n;j++){L[0][j]=j;pos[0][j]=j;usedc[j][j]=1;}
    for(int i=0;i<n;i++){L[i][0]=i;pos[i][i]=0;}
    // for rows >=1, col0 is fixed to i: mark usedc[0][i] as we go
    // handle: in rec, we need usedc[0][k]=1 before fillrow; but usedc[0][i] set by caller recursion
    // Simplest: in rec, set usedc[0][k]=1 and unset after.
    // But fillrow's cleanup unsets usedc[j][p[j]] for j>=1 only. Let's handle in rec.
    // We'll do: rec sets usedc[0][k]=1 before fillrow and resets after.
    // Need to modify rec: (done via wrapper) -- implement here inline
    // Redefine rec behavior: use a flag
    // Instead: call a wrapper
    extern void rec2(int k,int cur);
    rec2(1,0);
    printf("n=%d best=%d nodes=%ld\n",n,best,nodes);
    for(int i=0;i<n;i++){for(int j=0;j<n;j++)printf("%d ",bestL[i][j]);printf("\n");}
    return 0;
}
void rec2(int k,int cur){
    if(k==n){ if(cur>best){best=cur; memcpy(bestL,L,sizeof(L)); printf("new best %d (nodes %ld)\n",best,nodes); fflush(stdout);} return;}
    nodes++;
    if(cur + (n*(n-1)/2 - k*(k-1)/2)*(n/2) <= best) return;
    usedc[0][k]=1;
    memset(useds,0,sizeof(useds));
    p[0]=k; useds[k]=1;
    // fillrow will call rec for k+1 (which calls rec2). But rec is separate; make fillrow call rec2
    extern void fillrow2(int k,int cur,int c);
    fillrow2(k,cur,1);
    usedc[0][k]=0;
}
void fillrow2(int k,int cur,int c){
    if(c==n){
        for(int j=0;j<n;j++) L[k][j]=p[j];
        for(int j=0;j<n;j++) pos[k][p[j]]=j;
        int add=0;
        for(int r=0;r<k;r++) add+=tcnt(r,k);
        rec2(k+1,cur+add);
        return;
    }
    for(int s=0;s<n;s++){
        if(useds[s]||usedc[c][s]) continue;
        useds[s]=1; usedc[c][s]=1; p[c]=s;
        fillrow2(k,cur,c+1);
        useds[s]=0; usedc[c][s]=0;
    }
}
