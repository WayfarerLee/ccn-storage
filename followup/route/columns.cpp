// Movement projection, derived from ../isolation/price_exact5_11.cpp.
// The input B is the minimum admissible score minus 1, NOT the original cap.
// Emit every admissible H / positive-price U selection with its best singleton
// score. Later additions may have zero or negative marginal gain. Never delete
// a priced U simply because of this. The best score is a necessary condition.
// Every singleton subset required by the cover is handled in projection.py.
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <cstdint>
#include <numeric>
#include <functional>
#include <utility>
using namespace std;
using I=long long;using U=unsigned long long;
constexpr int N=175;
constexpr U core=((U(1)<<48)-1)^65535;
inline U bit(int i){return U(1)<<i;}
inline int count(U v){int n=0;while(v){v&=v-1;n++;}return n;}
int n,M[N][N],needmax,outs=0;
I d,B,W[N],A[N][N],minCore[N];
int missing[N]; U D[N],head=0;
long long visits=0,tests=0,attempts=0;
struct Pen{I f;int taken=0;};
vector<int>joins[N];
vector<Pen>fees;
vector<U>paired,separate;
U requiresHeavy[N], forbidsHeavy[N];
struct Lvl{int n,v[N];I gain[N],pref[N];U available;};
Lvl state[N];
int chosen[N],ns;
struct Pair{int id;I gain;bool operator<(const Pair &other)const{return gain==other.gain?id<other.id:gain>other.gain;}};
Pair ranked[32];
I tail_gain[33];int tail_n;
U assigned[N];
I winner;
U maskwin;
U open[N];
// Best singleton contribution with required hosts. Every selected pair costs d.
I opportunity(U required,U&sel){
    sel=required;I ret=0;int l=0;
    for(auto x:ranked)if(bit(x.id)&required){ret+=x.gain-l*d;l++;}
    for(auto x:ranked)if(!(bit(x.id)&required)){
        if(x.gain<=l*d)break;
        ret+=x.gain-l*d;sel|=bit(x.id);l++;
    }
    return ret;
}
int tried;bool aborted;
void fit(int dep,U req,I val,U current){
    if(val<=winner||aborted)return;
    if(++tried>3000000){aborted=true;return;}
    if(dep==ns){winner=val;maskwin=current;return;}
    ++attempts;
    int pick=-1,size=10000;U eligible=0;
    for(int h=dep;h<ns;h++){
        int v=chosen[h];U ok=open[v];
        for(int j=0;j<dep;j++)if(M[v][chosen[j]])ok&=~assigned[j];
        if(!ok)return;
        int q=count(ok)+64*count(ok&(current|head));
        if(q<size){pick=h;size=q;eligible=ok;}
    }
    swap(chosen[dep],chosen[pick]);
    U in=current|head;
    for(int p=0;p<2 && winner<val;p++){
        U rest=eligible&(p?~in:in);
        while(rest && winner<val){
            U b=rest&-rest;rest-=b;
            assigned[dep]=b;
            U next=req|(b&core),cc=current;
            I u=p?opportunity(next,cc):val;
            fit(dep+1,next,u,cc);
        }
    }
    swap(chosen[dep],chosen[pick]);
}
void checkGroup(I value){
    for(U h:paired)if((h&head)&&(h&head)!=h)return;
    // H alone is allowed on either side of a host/class split.
    for(int j=0;j<ns;j++) {
        int v=chosen[j];
        if((requiresHeavy[v]&head)!=requiresHeavy[v] || (forbidsHeavy[v]&head))return;
    }
    for(U h:separate)if((h&head)==h)return;
    ++tests;
    I rem=B-value;winner=rem;
    U affordable=head;
    for(int j=16;j<48;j++){
        U choice=0;
        if(opportunity(bit(j),choice)>rem)affordable|=bit(j);
    }
    for(int i=0;i<ns;i++)if(!(open[chosen[i]]=D[chosen[i]]&affordable))return;
    U initial=0;
    for(int i=0;i<tail_n;i++)initial|=bit(ranked[i].id);
    tried=0;aborted=false;
    fit(0,0,tail_gain[tail_n],initial);
    // Failure to finish a local fit cannot certify a price bound.
    if(aborted){fprintf(stderr,"fit unresolved\n");exit(51);}
    if(winner<=rem)return;
    printf("%lld %llu",value+winner,head|maskwin);
    for(int j=0;j<ns;j++)printf(" %d",chosen[j]); puts("");
    if(++outs>150000){fprintf(stderr,"too many\n");exit(4);}
}
// A single host can be forced if the other top choices still give a
// strictly violating score. All individually affordable hosts are offered
// together, even if a joint selection of all of them would be too expensive.
I forceOne[48];
void hostLimits(){
    I extra=0;
    for(int j=0;j<tail_n;j++)extra+=max(0LL,ranked[j].gain-(j+1)*d);
    for(int j=0;j<32;j++)
        forceOne[ranked[j].id]=(j<tail_n)?tail_gain[tail_n]:ranked[j].gain+extra;
}
bool possible(I threshold,U allowedhead){
    U hosts=allowedhead;
    for(int j=16;j<48;j++)if(forceOne[j]>threshold)hosts|=bit(j);
    U domain[N]; int single[N],len=0;
    for(int j=0;j<ns;j++){
        int x=chosen[j];
        domain[x]=D[x]&hosts;
        if(!domain[x])return false;
        if(!(domain[x]&(domain[x]-1)))single[len++]=x;
    }
    // Propagate only mandatory cells of already selected classes.
    // Later additions may restrict these possibilities but never enlarge them.
    while(len){
        int x=single[--len];
        for(int j=0;j<ns;j++){
            int y=chosen[j];
            if(M[x][y]&&(domain[x]&domain[y])){
                domain[y]&=~domain[x];
                if(!domain[y])return false;
                if(!(domain[y]&(domain[y]-1)))single[len++]=y;
            }
        }
    }
    return true;
}
// At least m-missing[v] chosen singleton cells incur costs against v.
// Subtract shared pair losses once, charging both remaining margins.
I maxnew(Lvl&L,int m,bool save){
    I sum=0,R[N];
    for(int i=0;i<L.n;i++){
        int v=L.v[i];I x=L.gain[v]-minCore[v]*max(0,m-missing[v]);
        if(x<0)x=0;
        for(int j=0;j<i&&x;j++){
            if(!R[j])continue;
            I y=min(x,min(R[j],A[v][L.v[j]]));
            x-=y;R[j]-=y;
        }
        R[i]=x;sum+=x;
        if(save)L.pref[i]=sum;
    }
    return sum;
}
void visit(int depth,I base){
    ++visits;
    Lvl& L=state[depth];
    I total=0;
    for(int i=0;i<32;i++){I z=L.gain[i+16];ranked[i]={i+16,z};if(z>0)total+=z;}
    for(int i=0;i<L.n;i++)total+=max(0LL,L.gain[L.v[i]]);
    if(base+total<=B)return;
    sort(ranked,ranked+32);
    tail_n=0;
    for(int i=0;i<32&&ranked[i].gain>i*d;i++){
        tail_gain[i+1]=tail_gain[i]+ranked[i].gain-i*d;
        ++tail_n;
    }
    I u=base+tail_gain[tail_n];
    hostLimits();
    if(u>B&&possible(B-base,head))checkGroup(base);
    if(!L.n)return;
    I sum=maxnew(L,0,true);
    if(u+sum<=B)return;
    if(ns && !possible(B-base-sum,head|L.available))return;
    if(base+sum<=B){
        bool ok=false;
        for(int l=1;l<=tail_n;l++)if(base+tail_gain[l]+sum>B && base+tail_gain[l]+maxnew(L,l,false)>B){ok=true;break;}
        if(!ok)return;
    }
    U remaining=L.available;
    Lvl&next=state[depth+1];
    for(int i=L.n-1;i>=0&&u+L.pref[i]>B;i--){
        int x=L.v[i];I gain=L.gain[x];
        if(x<16)remaining^=bit(x);
        if(gain<=0 && gain+u+(i?L.pref[i-1]:0)<=B)continue;
        if(x>=48 && !(D[x]&(head|remaining|core)))continue;
        if(x<16)head|=bit(x);
        else chosen[ns++]=x;
        bool ok=true;
        for(int j=0;j<ns;j++)if(!(D[chosen[j]]&(head|remaining|core))){ok=false;break;}
        for(U h:separate)if((head&h)==h)ok=false;
        for(U h:paired)if((head&h)&&((head|remaining)&h)!=h)ok=false;
        if(ok){
            I loss=0;
            for(int r:joins[x])if(++fees[r].taken==2)loss+=fees[r].f;
            next.n=0;next.available=remaining;
            for(int j=0;j<i;j++){
                int v=L.v[j];
                I z=L.gain[v]-A[x][v];
                if(v>=48 && !(D[v]&(head|remaining|core)))continue;
                next.v[next.n++]=v;
                next.gain[v]=z;
            }
            for(int j=16;j<48;j++)next.gain[j]=L.gain[j]-A[x][j];
            visit(depth+1,base+gain-loss);
            for(int r:joins[x])fees[r].taken--;
        }
        if(x<16)head^=bit(x);
        else --ns;
    }
}
int main(){
    int m;
    if(scanf("%d%lld%lld%d%d",&n,&d,&B,&m,&needmax)!=5||n<=48||n>=N||d<=0||d>100000000||B<0||B>100000000000LL||needmax!=1||m<0||m>1000)return 2;
    for(int i=0;i<n;i++){int r;if(scanf("%lld%llu%d",&W[i],&D[i],&r)!=3||W[i]<0||W[i]>100000000000LL||D[i]==0||D[i]>=bit(48))return 2;}
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){
        if(scanf("%d",&M[i][j])!=1||M[i][j]<0||M[i][j]>100662)return 2;
        if((i==j&&M[i][j])||(i>j&&M[i][j]!=M[j][i]))return 2;
        if(i>j&&i<48&&j>=16&&M[i][j]!=1)return 2;
        A[i][j]=d*M[i][j];
    }
    for(int t=0;t<m;t++){
        int x,y,z;I fee;
        if(scanf("%d%d%d%lld",&x,&y,&z,&fee)!=4)return 2;
        if(fee<0||fee>100000000000LL||x==y||x==z||y==z)return 2;
        for(int v:{x,y,z})if(v<0||v>=n||(v>=16&&v<48))return 2;
        fees.push_back({fee,0});
        joins[x].push_back(t);joins[y].push_back(t);joins[z].push_back(t);
    }
    int c;while(scanf("%d",&c)==1){
        if(!c||c>69631||c< -69631)return 2;
        int code=abs(c);
        if(code>=65536){
            int h=(code-65536)/256,v=code%256;
            if(h>=16||v<48||v>=n)return 2;
            if(c>0)requiresHeavy[v]|=bit(h);else forbidsHeavy[v]|=bit(h);
        } else if(c>0)paired.push_back(c);
        else separate.push_back(-c);
    }
    Lvl& L=state[0];L.n=0;L.available=65535;
    I key[N];
    for(int i=0;i<n;i++){
        L.gain[i]=W[i];
        if(i<16 || (i>=48&&W[i])) L.v[L.n++]=i;
        minCore[i]=I(1)<<55;
        for(int j=16;j<48;j++)if(M[i][j])minCore[i]=min(minCore[i],A[i][j]);else missing[i]++;
        if(minCore[i]==I(1)<<55)minCore[i]=0;
    }
    int wgt=95,boost=0;
    for(int j=0;j<L.n;j++){
        int v=L.v[j];int degree=0;
        for(int i=0;i<L.n;i++)degree+=M[v][L.v[i]]!=0;
        key[v]=W[v]*wgt+27*d*degree+(v<16?boost*d:0);
    }
    sort(L.v,L.v+L.n,[&](int a,int b){return key[a]!=key[b]?key[a]<key[b]:a<b;});
    visit(0,0);
    printf("ok %lld %lld %lld\n",visits,tests,attempts);
}
