#include <stdio.h>
#include <stdlib.h>
#include <string.h>

int n;
int L[10][10];
int colmask[10];
int best; int bestL[10][10];
long long cnt;
int tv[10][10];
int tau[10],seen[10];

int comp_t(int r1,int r2){
    for(int c=0;c<n;c++) tau[L[r1][c]]=L[r2][c];
    for(int i=0;i<n;i++) seen[i]=0;
    int t=0;
    for(int x=0;x<n;x++) if(!seen[x]&&tau[x]!=x){ int y=x,len=0; while(!seen[y]){seen[y]=1;y=tau[y];len++;} if(len==2)t++; }
    return t;
}

void evaluate(void){
    int tot=0;
    for(int i=0;i<n;i++)for(int j=i+1;j<n;j++) tot+=comp_t(i,j);
    if(tot>best){ best=tot; memcpy(bestL,L,sizeof L); }
}

void rec(int r){
    if(r==n){ cnt++; evaluate(); return; }
    /* row r: L[r][0]=r (reduced), and row r must be a permutation with L[r][0]=r */
    int used[10]; memset(used,0,sizeof used);
    used[r]=1;
    L[r][0]=r;
    /* choose L[r][1..n-1] */
    /* recursive fill of columns */
    int c=1;
    /* iterative via recursion on columns */
    void fillcol(int c);
    /* can't nest functions in C; do explicit stack below */
    (void)c;
}

/* explicit backtracking over cells (r,c) with r>=1, c>=1 */
int rowused[10][10]; /* rowused[r][sym] */
int colused[10][10];
void bt(int r,int c){
    if(r==n){ cnt++; evaluate(); return; }
    if(c==n){ bt(r+1,1); return; }
    int start=0;
    for(int s=0;s<n;s++){
        if(s==r && c==0) continue;
        if(rowused[r][s]) continue;
        if(colused[c][s]) continue;
        L[r][c]=s; rowused[r][s]=1; colused[c][s]=1;
        bt(r,c+1);
        rowused[r][s]=0; colused[c][s]=0;
    }
}

int main(int argc,char**argv){
    n=atoi(argv[1]);
    memset(rowused,0,sizeof rowused); memset(colused,0,sizeof colused);
    /* reduced: first row 0..n-1, first column 0..n-1 */
    for(int c=0;c<n;c++){ L[0][c]=c; rowused[0][c]=1; colused[c][c]=1; }
    for(int r=1;r<n;r++){ L[r][0]=r; rowused[r][r]=1; }
    cnt=0; best=-1;
    bt(1,1);
    printf("n=%d reduced=%lld best=%d\n",n,cnt,best);
    for(int i=0;i<n;i++){ for(int j=0;j<n;j++) printf("%d ",bestL[i][j]); printf("\n"); }
    return 0;
}
