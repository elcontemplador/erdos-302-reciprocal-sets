/* Test integer deletion heuristics. The returned sets need separate checking. */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API
#endif
typedef uint32_t U;
typedef uint64_t L;
typedef struct {U v[3];} edge;
typedef struct {U u, score;} key;
static U gcd0(U a,U b){while(b){U t=a%b;a=b;b=t;}return a;}
static int cmp(const void *p,const void *q){
 const key *x=p,*y=q;
 return x->score!=y->score? (x->score<y->score?-1:1):
 (x->u<y->u?-1:x->u!=y->u);
}
static U best(U i,U j,U *score){
 if(score[i]!=score[j])return score[i]>score[j]?i:j;
 return i<j?i:j;
}
static U weight(U i,U n,U even,U fall){
 U v=4096-(L)fall*i/n;
 L m=(L)v*v/4096;
 return (m*m/4096)*(i%2?100:even)/100;
}
API int getset(int N,U method,U even,U fall, unsigned char *bits){
 if(N<2 || N>10000000 || method>2 || even>500 || fall>4095)return -1;
 U n=N,m=0;
 for(U v=2;v*v<=n;v++)
   for(U u=1;u<v && v*(u+v)<=n;u++)if(gcd0(u,v)==1)
      m+=n/(v*(u+v));
 edge *E=malloc((size_t)(m+1)*sizeof(edge));
 U *D=calloc(n+2,sizeof(U)),*I=calloc(n+2,sizeof(U)),*W=calloc(n+2,sizeof(U));
 U *A=malloc((size_t)(3*m+1)*sizeof(U)),*S=calloc(n+2,sizeof(U));
 U *order=calloc(n+2,sizeof(U));
 key *P=calloc(n+1,sizeof(key));
 unsigned char *gone=calloc(m+1,1);
 if(!E||!D||!I||!W||!A||!S||!order||!P||!gone){
    free(E);free(D);free(I);free(W);free(A);free(S);free(order);free(P);free(gone);return -2;
 }
 U e=0;
 for(U v=2;v*v<=n;v++)
   for(U u=1;u<v && v*(u+v)<=n;u++)if(gcd0(u,v)==1)
     for(U g=1;g*v*(u+v)<=n;g++){
       U a=g*u*v,b=g*u*(u+v),c=g*v*(u+v);
       E[e++]=(edge){{a,b,c}};D[a]++;D[b]++;D[c]++;
     }
 memset(bits,0,n+1);
 for(U i=1;i<=n;++i){
   I[i]=I[i-1]+D[i];
   W[i]=weight(i,n,even,fall);
   S[i]=D[i]*W[i];
   P[i-1]=(key){i,S[i]};
 }
 I[n+1]=3*m;
 for(e=0;e<m;e++)for(int j=0;j<3;j++){U i=E[e].v[j];A[--I[i]]=e;}
 if(method==0){
   memset(bits+1,1,n);
   for(e=0;e<m;e++){
      U *v=E[e].v;
      bits[best(best(v[0],v[1],S),v[2],S)]=0;
   }
 }
 if(method==1){
   qsort(P,n,sizeof(key),cmp);
   for(U k=n;k-->0;)order[k]=P[n-1-k].u;
 }
 if(method==2){
   U *heap=S; /* priority by score, updated in place */
   for(U i=1;i<=n;i++){order[i]=i;P[i].u=i;}
   #define SWAP(r,t) do{U u0=order[r],v0=order[t];order[r]=v0;order[t]=u0;P[v0].u=r;P[u0].u=t;}while(0)
   #define FIX(z,top) do{U k=(z);while(2*k<=(top)){U l=2*k;if(l+1<=(top)&&best(order[l],order[l+1],heap)==order[l+1])l++;if(best(order[k],order[l],heap)==order[k])break;SWAP(k,l);k=l;}}while(0)
   for(U i=n/2;i>=1;--i) FIX(i,n);
   for(U i=n;i>=1;--i){
     U u=order[1];
     SWAP(1,i);
     FIX(1,i-1);
     for(U z=I[u];z<I[u+1];++z){
       U e0=A[z];
       if(gone[e0])continue;
       gone[e0]=1;
       for(int j=0;j<3;j++){
          U v=E[e0].v[j];
          if(v==u)continue;
          S[v]-=W[v];
          FIX(P[v].u,i-1);
       }
     }
   }
 }
 if(method){
   for(U j=0;j<n;j++){
     U u=method==1?P[j].u:order[j+1];
     unsigned char allowed=1;
     for(U z=I[u];z<I[u+1];++z){
       U *v=E[A[z]].v;
       if(bits[v[0]]+bits[v[1]]+bits[v[2]]>=2){allowed=0;break;}
     }
     bits[u]=allowed;
   }
 }
 int cnt=0;
 for(U i=1;i<=n;i++)cnt+=bits[i];
 for(e=0;e<m;e++){
    U *v=E[e].v;
    if(bits[v[0]]&&bits[v[1]]&&bits[v[2]]){cnt=-3;break;}
 }
 free(E);free(D);free(I);free(W);free(A);free(S);free(order);free(P);free(gone);return cnt;
}
