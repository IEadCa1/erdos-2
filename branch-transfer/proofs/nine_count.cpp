// Enumerate all short symmetric conflicts for the stated modulus-nine form.
// Input contains affine inequalities on the original 56 entries. Verify every
// one on all rooted two-level partition patterns before using any of them.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;
using I = int64_t;
using Price = array<I,57>;
using Symmetric = array<I,15>;
using Index = array<int,14>;
using Tuple = array<int,8>;
static void need(bool ok) {
    if (!ok) throw runtime_error("modulus nine verification");
}

static int kind(int i, int j) {
    if (i==0) return min(j,3);
    if (i==1) return j==2 ? 4 : 5;
    return i==2 ? 6 : 7;
}

// A pattern records 1, then the 28 agreements modulo three, then
// the 28 full agreements. Only store the indices which equal 1.
static vector<vector<int>> patterns;
static void extend(Tuple& w, int done, int used, array<int,3>& bins) {
    if (done==8) {
        vector<int> ix(1,0);
        int t=0;
        for (int d : {3,9}) {
            for (int i=0;i<7;i++) for (int j=i+1;j<8;j++) {
                ++t;
                if ((w[i]-w[j])%d==0) ix.push_back(t);
            }
        }
        patterns.push_back(ix);
        return;
    }
    // Name the first branches in order of appearance. Inside each
    // branch name the second symbols independently by the same rule.
    for (int a=0;a<3 && a<=used;a++) {
        int count=bins[a];
        for (int b=0;b<3 && b<=count;b++) {
            w[done]=a+3*b;
            bins[a]=max(count,b+1);
            extend(w,done+1,max(used,a+1),bins);
            bins[a]=count;
        }
    }
}

static Symmetric verify(const Price& p) {
    // All sums below have at most 57 terms, each of magnitude <=100000.
    for (I x:p) need(-100000<=x && x<=100000);
    bool freeCoordinate=false;
    Symmetric q{};
    q[0]=p[0];
    int t=0;
    for (int i=0;i<7;i++) for (int j=i+1;j<8;j++) {
        ++t;
        I u=p[t],v=p[28+t];
        freeCoordinate |= (u==0 || v==0 || 3*u+v==0);
        int r=kind(i,j);
        q[r]+=u;
        q[7+r]+=v;
    }
    need(freeCoordinate);
    for (const auto& ix:patterns) {
        I val=0;
        for(int i:ix) val+=p[i];
        need(val>=0);
    }
    return q;
}

struct Row {
    I constant, offset;
    int size;
    array<int,14> pos;
    array<I,14> coeff;
};
static vector<Row> all;
static void enter(Symmetric q,I offset) {
    // At reference pairs use A and A-B as trial coordinates. Each is
    // an integer from zero through the candidate common denominator.
    for (int i=1;i<=3;i++) {
        q[i]+=q[7+i];
        q[7+i]=-q[7+i];
    }
    Row r{};
    r.constant=q[0];
    r.offset=offset;
    for (int j=0;j<14;j++) if(q[j+1]!=0) {
        r.pos[r.size]=j;
        r.coeff[r.size++]=q[j+1];
    }
    all.push_back(r);
}

static I nodes=0, leaves=0;
struct Box {
    Index lo,hi;
    bool tighten(int den) {
        bool change=true;
        while (change) {
            change=false;
            for (const Row& row:all) {
                I cap=den*row.constant+row.offset;
                for(int j=0;j<row.size;j++) {
                    int t=row.pos[j];
                    I a=row.coeff[j];
                    cap+=a*(a>0 ? hi[t] : lo[t]);
                }
                if(cap<0) return false;
                // Changing the end opposite the maximizing one does not
                // change cap. No discarded lattice point can satisfy the row.
                for(int j=0;j<row.size;j++) {
                    int t=row.pos[j];
                    I a=row.coeff[j], h=a>0 ? a : -a;
                    if(cap<h*(hi[t]-lo[t])) {
                        int width=int(cap/h);
                        if(a>0) lo[t]=hi[t]-width;
                        else hi[t]=lo[t]+width;
                        change=true;
                    }
                }
            }
        }
        return true;
    }

    void search(int den) {
        ++nodes;
        if(!tighten(den)) return;
        int slot=-1,best=10;
        for(int t:{9,2,8,1,7,0,13,6,12,5,11,4,10,3}) {
            int w=hi[t]-lo[t];
            if(w>0 && w<best) {
                slot=t;
                best=w;
            }
        }
        if(slot<0) {
            ++leaves;
            cout<<"Table "<<den;
            for(int i=0;i<14;i++)
                cout<<" "<<(i>=7 && i<10 ? lo[i-7]-lo[i] : lo[i]);
            cout<<'\n';
        } else {
            for(int t=lo[slot];t<=hi[slot];t++) {
                Box child=*this;
                child.lo[slot]=child.hi[slot]=t;
                child.search(den);
            }
        }
    }
};

int main(int argc,char** argv){
    need(argc==2);
    Tuple w{};
    array<int,3> bins{1,0,0};
    extend(w,1,1,bins);
    need(patterns.size()==91738);
    ifstream fp(argv[1]);
    need(bool(fp));
    Price p{};
    for(int t=0;t<437;t++) {
        for(I& x:p) need(bool(fp>>x));
        enter(verify(p),0);
    }
    string junk;
    need(!(fp>>junk) && fp.eof());
    cout<<"Two-level patterns "<<patterns.size()<<" verified projection cuts "<<all.size()<<endl;
    // The designated affine form is integral on counts. Require it to
    // have value at most -1. Its validity is checked separately in nine.py.
    enter({-84,-25,-41,-165,6,20,40,60,39,69,270,-9,-30,-60,-90},-1);
    for(int den=1;den<=8;den++) {
        Box box{};
        box.hi.fill(den);
        box.search(den);
        cout<<"Through denominator "<<den<<" boxes "<<nodes<<" candidates "<<leaves<<endl;
    }
    need(leaves==4);
    cout<<"Exhausted all eight denominators"<<endl;
}
