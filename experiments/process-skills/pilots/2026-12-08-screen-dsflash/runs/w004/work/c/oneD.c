#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int n;
int in[64];
int best; char bestset[64]; char cur[64];
/* triples: for each p (max element) list of pairs */
int cnt[64]; int pa[64][400], pb[64][400];
void dfs(int p, int sz){
    if(sz + (n-p) <= best) return;
    if(p==n){ if(sz>best){best=sz; memcpy(bestset,cur,n);} return; }
    /* try include p: check all triples with max p */
    int ok=1;
    for(int i=0;i<cnt[p];i++) if(in[pa[p][i]]&&in[pb[p][i]]){ok=0;break;}
    if(ok){ in[p]=1; cur[p]=1; dfs(p+1,sz+1); in[p]=0; cur[p]=0; }
    dfs(p+1,sz);
}
int main(int argc,char**argv){
    n=atoi(argv[1]);
    for(int p=0;p<n;p++) cnt[p]=0;
    /* enumerate triples {a,b,c} with a+2b=3c or a+2c=3b or b+2a=3c  (all assignments) */
    for(int a=0;a<n;a++)for(int b=0;b<n;b++)for(int c=0;c<n;c++){
        if(a==b||b==c||a==c) continue;
        if(a+2*b==3*c){
            /* triple set {a,b,c}; record at max */
            int t[3]={a,b,c}; 
            int mx=-1; for(int k=0;k<3;k++) if(t[k]>mx) mx=t[k];
            int o[2],j=0; for(int k=0;k<3;k++) if(t[k]!=mx) o[j++]=t[k];
            /* avoid duplicates: only record if a is min? use canonical: record when c is mid? simpler: use bitmask dedupe */
            /* check not already recorded */
            int dup=0;
            for(int i=0;i<cnt[mx];i++){ if((pa[mx][i]==o[0]&&pb[mx][i]==o[1])||(pa[mx][i]==o[1]&&pb[mx][i]==o[0])) {dup=1;break;} }
            if(!dup){ pa[mx][cnt[mx]]=o[0]; pb[mx][cnt[mx]]=o[1]; cnt[mx]++; }
        }
    }
    best=0; memset(in,0,sizeof in); memset(cur,0,sizeof cur);
    dfs(0,0);
    printf("n=%d max1D=%d : ",n,best);
    for(int i=0;i<n;i++) if(bestset[i]) printf("%d ",i);
    printf("\n");
    return 0;
}
