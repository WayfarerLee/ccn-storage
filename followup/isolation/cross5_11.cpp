// Integer separation of a parent-group score over feasible cells. 16 fixed bundles, 32 singleton anchors, rest optional.
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <algorithm>
#include <cstdint>
#include <numeric>
#include <functional>
using namespace std;
using I=long long;using U=unsigned long long;
constexpr int N=210;
int n,cost[N][N],width[N],orderU[N],nu;
I w[N],d,cut,net[32],best,need;
U dom[N],heavy,bmask,allmask=(1ULL<<48)-1;
struct Set{vector<int> a;I p;int cnt;};
vector<Set> sets; vector<int> adj[N];
U assigned[N],allowed[N];
int cr[32],assignorder[N],na;
int nout,limit;
long long visited;
vector<int> eq_sep,ne_sep; U sameH[N],diffH[N];
inline U bit(int i){return U(1)<<i;}
inline int count(U t){int c=0;while(t){t&=t-1;++c;}return c;}
inline int first(U v){int j=0;while((v&1)==0){++j;v>>=1;}return j;}
I addset(int v){I fee=0;for(int j:adj[v])if(++sets[j].cnt==2)fee+=sets[j].p;return fee;}
void dropset(int v){for(int j:adj[v])--sets[j].cnt;}
I potential(U must,U &chosen){
    I amt=0;int t=0;chosen=must;
    for(int z=0;z<32;z++)if(must&bit(16+z)){amt+=net[z]-d*t;++t;}
    for(int a:cr)if(!(must&bit(16+a))){
        if(net[a]<=d*t)break;
        amt+=net[a]-d*t;chosen|=bit(16+a);++t;
    }
    return amt;
}
// Restrict possible cells to those able to beat the current threshold even if
// all other optional assignments are ignored.
void fit(int dep,U must,I val,U chosen,U valid){
    if(val<=best)return;
    if(dep==na){best=val;bmask=chosen;return;}
    int at=-1,room=99;U avail=0;
    for(int j=dep;j<na;j++){
        int v=assignorder[j];U ok=allowed[v]&valid;
        for(int h=0;h<dep;h++){int b=assignorder[h];if(cost[v][b])ok&=~assigned[b];}
        if(!ok)return;
        int sz=count(ok);
        if(sz<room){room=sz;at=j;avail=ok;}
    }
    swap(assignorder[dep],assignorder[at]);
    int v=assignorder[dep];
    for(int rep=0;rep<2;rep++){
        U a=avail&(rep?~(chosen|heavy):(chosen|heavy));
        while(a){
            U q=a&-a;a-=q;
            assigned[v]=q;
            U tst=chosen,m=must|(q&~heavy);
            I up=rep?potential(m,tst):val;
            if(up<=best)continue;
            U next=valid;
            if(m!=must && dep+1<na){
                U left=valid&~(heavy|tst);
                while(left){
                    U b=left&-left,z;left-=b;
                    if(potential(m|b,z)<=best)next^=b;
                }
            }
            fit(dep+1,m,up,tst,next);
            if(best>=val || best>need)break;
        }
        if(best>=val || best>need)break;
    }
    swap(assignorder[dep],assignorder[at]);
}
void test(I base,U fallback,I bound){
    ++visited;
    best=cut-base;
    if(!na){best=bound;bmask=fallback;}
    else{
        for(int i=0;i<na;i++)allowed[assignorder[i]]=dom[assignorder[i]]&(heavy|(allmask&~65535ULL));
        U valid=heavy|fallback;
        for(int j:cr)if(!(fallback&bit(j+16))){U z;if(potential(bit(j+16),z)<=best)break;valid|=bit(j+16);}
        need=best;
        fit(0,0,bound,fallback,valid);
    }
    if(best<=cut-base)return;
    ++nout;
    printf("%lld %llu",base+best,heavy|bmask);
    for(int i=0;i<na;i++)printf(" %d",assignorder[i]);
    puts("");
    if(nout>=limit)exit(3);
}
struct Item{int j;I w;};
int zeros[N]; I cheap[N]; long long seen=0;
// Each optional block must pay at least cheap[v]*(r-zeros[v]) for
// r singleton seats. For two optional blocks, choosing both incurs their
// pair cost; omitting either loses its unused contribution. Never reuse it.
I deduce(Item* items,int len,int sz,I *pref) {
    I sum=0,left[N];
    for(int i=len-1;i>=0;i--){
        int v=items[i].j;
        I x=max(0LL,items[i].w-cheap[v]*max(0,sz-zeros[v]));
        for(int j=len-1;j>i && x>0;j--) if(left[j]&&cost[v][items[j].j]){
            I take=min(x,min(left[j],d*cost[v][items[j].j]));
            x-=take;left[j]-=take;
        }
        left[i]=x;sum+=x;if(pref)pref[i]=sum;
    }
    return sum;
}
bool possible(U allow){
    U mask[N];
    for(int i=0;i<na;i++){
        int v=assignorder[i];
        U a=allow&dom[v];
        for(int j=0;j<i;j++)if(cost[v][assignorder[j]] && !(mask[j]&(mask[j]-1)))a&=~mask[j];
        if(!a)return false;
        mask[i]=a;
    }
    return true;
}
// Use the sorted singleton scores before descending to children. A child
// recomputes its own ordering. No sibling uses that ordering on return.
void dfs(I base,Item* items,int len,I rem){
    ++seen;
    I pref[N];
    I up=deduce(items,len,0,pref);
    if(!len)up=0;
    I gross=0;for(int z=0;z<32;z++)gross+=max(0LL,net[z]);
    if(base+up+gross<=cut)return;
    for(int j=0;j<32;j++)cr[j]=j;
    sort(cr,cr+32,[](int a,int b){return net[a]>net[b]||(net[a]==net[b]&&a<b);});
    U cm=0;I extra=potential(0,cm);
    if(base+extra+up<=cut)return;
    if(base+up<=cut) {
       I cv=base;
       bool live=false;
       for(int t=0;t<32;t++){
          I g=net[cr[t]]-d*t;if(g<=0)break;
          cv+=g;
          if(cv+up>cut && cv+deduce(items,len,t+1,nullptr)>cut){live=true;break;}
       }
       if(!live)return;
    }
    if(na){
        U allow=heavy|cm;
        for(int j:cr)if(!(cm&bit(j+16))){
            U z;
            if(base+up+potential(bit(j+16),z)<=cut)break;
            allow|=bit(j+16);
        }
        if(!possible(allow))return;
    }
    if(base+extra>cut)test(base,cm,extra);
    Item tail[N];
    for(int i=0;i<len;i++){
        if(base+extra+pref[i]<=cut)break;
        int v=items[i].j;I g=items[i].w;rem-=g;
        I fee=addset(v);
        if(g>0){
            int r=0;I sum=0;
            for(int j=i+1;j<len;j++){
                int b=items[j].j;I q=items[j].w-d*cost[v][b];
                if(q>0){tail[r++]={b,q};sum+=q;}
            }
            if(base+g-fee+sum+extra>cut){
                assignorder[na++]=v;
                for(int j=0;j<32;j++)net[j]-=d*cost[v][16+j];
                dfs(base+g-fee,tail,r,sum);
                for(int j=0;j<32;j++)net[j]+=d*cost[v][16+j];
                --na;
            }
        }
        dropset(v);
    }
}
I marg[N],maxcore[1][800],future[N];
void heads(int j,I base,int size){
    if(base+future[j]+maxcore[0][size]<=cut)return;
    if(j==16){
        for(int v:eq_sep)if((heavy&v)!=0&&(heavy&v)!=v)return;
        for(int v:ne_sep)if((heavy&v)==v)return;
        I sum=0;int l=0;Item list[N];
        for(int k=0;k<nu;k++){
            int v=orderU[k];I u=marg[v];
            if(u>0 && !(sameH[v]&~heavy) && !(diffH[v]&heavy) && (dom[v]&(heavy|~65535ULL))){sum+=u;list[l++]={v,u};}
        }
        if(base+sum+maxcore[0][size]<=cut)return;
        for(int k=0;k<32;k++)net[k]=w[16+k]-d*size;
        dfs(base,list,l,sum);return;
    }
    heads(j+1,base,size);
    heavy|=bit(j);I v=marg[j]-addset(j);
    for(int a=j+1;a<n;a++)marg[a]-=d*cost[j][a];
    heads(j+1,base+v,size+width[j]);
    for(int a=j+1;a<n;a++)marg[a]+=d*cost[j][a];
    dropset(j);heavy^=bit(j);
}
int main(){
    int m;if(scanf("%d%lld%lld%d%d",&n,&d,&cut,&m,&limit)!=5||n<=48||n>=N||d<1||d>100000000||cut<0||cut>1000000000000LL||m<0||m>1000||limit!=1)return 2;
    for(int i=0;i<n;i++)if(scanf("%lld%llu%d",&w[i],&dom[i],&width[i])!=3)return 2;
    int total=0;
    for(int i=0;i<n;i++){
        if(w[i]<0||w[i]>1000000000000LL||width[i]<1||width[i]>767)return 2;
        total+=width[i];
    }
    if(total!=767)return 2;
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(scanf("%d",&cost[i][j])!=1||cost[i][j]<0||cost[i][j]>100662)return 2;
    for(int j=0;j<m;j++){
        int a,b,c;I fee;
        if(scanf("%d%d%d%lld",&a,&b,&c,&fee)!=4)return 2;
        sets.push_back({{a,b,c},fee,0});
        if(fee<0||fee>1000000000000LL||a==b||a==c||b==c)return 2;
        for(int v:{a,b,c}) {if(v<0||v>=n||(v>=16&&v<48))return 2;adj[v].push_back(j);}
    }
    int uv;while(scanf("%d",&uv)==1){
        if(uv>69631||uv< -69631||!uv)return 2;
        if(abs(uv)>65535){int j=abs(uv)%256,h=(abs(uv)-65536)/256; if(j<48||j>=n||h>=16)return 2; if(uv>0)sameH[j]|=bit(h);else diffH[j]|=bit(h);}
        else if(uv>0)eq_sep.push_back(uv);else ne_sep.push_back(-uv);}
    for(int j=48;j<n;j++){
        cheap[j]=100000000000000LL;for(int a=16;a<48;a++){if(cost[j][a])cheap[j]=min(cheap[j],d*cost[j][a]);else zeros[j]++;}
    }
    for(int j=48;j<n;j++)if(w[j]>0)orderU[nu++]=j;
    sort(orderU,orderU+nu,[](int a,int b){return w[a]>w[b]||(w[a]==w[b]&&a<b);});
    I core[32];copy(w+16,w+48,core);sort(core,core+32,greater<I>());
    for(int s=0;s<800;s++)for(int a=0;a<32;a++)maxcore[0][s]+=max(0LL,core[a]-d*(a+s));
    copy(w,w+n,marg);
    for(int j=n-1;j>=0;j--)future[j]=future[j+1]+((j<16||j>=48)?max(0LL,w[j]):0);
    heads(0,0,0);
    printf("ok %lld %lld %d\n",seen+1,visited,nout);
}
