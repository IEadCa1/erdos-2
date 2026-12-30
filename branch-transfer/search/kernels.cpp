// Optional floating-point search only. No routine here runs in the checker.
#include <algorithm>
#include <cstddef>
#include <cstdint>

using Index = std::int32_t;

// A retained coefficient is bounded by its eligible pair price. Put the
// same coefficient into each matrix up to the specified depth.
extern "C" double edges(int columns, int count, int depth, int size,
                        const Index *i, const Index *j, const double *cap,
                        const double *current, const double *x, double *grad,
                        double *updated, double step) {
    const std::ptrdiff_t stride = std::ptrdiff_t(size) * columns;
    double total = 0;
    for (int k=0; k<count; ++k) {
        auto a = std::ptrdiff_t(i[k])*columns;
        auto b = std::ptrdiff_t(j[k])*columns;
        double score = 1;
        for (int t=0; t<depth; ++t) {
            const double *row=x+t*stride;
            double dot = 0;
            for (int q=0; q<columns; ++q) dot += row[a+q]*row[b+q];
            score += dot*(1<<t);
        }
        const double penalty=step*cap[k];
        double h=std::clamp(current[k]+penalty*score, 0., cap[k]);
        updated[k]=h;
        double delta=h-current[k];
        total += h*score-delta*delta/(2*penalty);
        if (h==0) continue;
        for (int t=0; t<depth; ++t) {
            const double *row=x+t*stride;
            double *g=grad+t*stride;
            double v=h*(1<<t);
            for (int q=0; q<columns; ++q) {
                g[a+q]+=v*row[b+q];
                g[b+q]+=v*row[a+q];
            }
        }
    }
    return total;
}

// Sibling inequalities use any two original or residual laws. The sign
// changes only at the last level. Return half-gradients before level scaling.
extern "C" double siblings(int columns, int count, int size, const Index *records,
                           const double *x, double *grad, const double *current,
                           const double *penalty, double *updated) {
    const std::ptrdiff_t stride=std::ptrdiff_t(size)*columns;
    double total=0;
    for (int k=0; k<count; ++k) {
        auto a=std::ptrdiff_t(records[4*k])*columns;
        auto b=std::ptrdiff_t(records[4*k+1])*columns;
        int last=records[4*k+2], sign=records[4*k+3];
        double score=1;
        for (int t=0; t<=last; ++t) {
            const double *row=x+t*stride;
            double dot=0;
            for(int q=0; q<columns; ++q) dot+=row[a+q]*row[b+q];
            score+=(1<<t)*(t==last ? sign:1)*dot;
        }
        double h=std::max(0.,current[k]-penalty[k]*score);
        updated[k]=h;
        total+=(h-current[k])*(h+current[k])/(2*penalty[k]);
        if (h==0) continue;
        for (int t=0; t<=last; ++t) {
            const double *row=x+t*stride;
            double *g=grad+t*stride;
            double v=-h*.5*(t==last ? sign:1);
            for (int q=0; q<columns; ++q) {
                g[a+q]+=v*row[b+q];
                g[b+q]+=v*row[a+q];
            }
        }
    }
    return total;
}

// A general multi-level inequality is 1+sum c[k] <z[t,i],z[t,j]> >= 0.
// Group terms of one inequality consecutively. Output the half-gradient
// before the per-level factor of 2**t, as for the sibling routine.
extern "C" double word_cuts(int columns, int count, int size,
                            const Index *offset, const Index *term,
                            const double *coeff, const double *x, double *grad,
                            const double *current, const double *penalty,
                            double *updated) {
    const std::ptrdiff_t stride=std::ptrdiff_t(size)*columns;
    double total=0;
    for (int k=0;k<count;++k) {
        double score=1;
        for (int e=offset[k];e<offset[k+1];++e) {
            auto row=x+term[3*e]*stride;
            auto a=row+std::ptrdiff_t(term[3*e+1])*columns;
            auto b=row+std::ptrdiff_t(term[3*e+2])*columns;
            double dot=0;
            for (int j=0;j<columns;++j) dot+=a[j]*b[j];
            score+=coeff[e]*dot;
        }
        double h=std::max(0.,current[k]-penalty[k]*score);
        updated[k]=h;
        total+=(h-current[k])*(h+current[k])/(2*penalty[k]);
        if (h==0) continue;
        for (int e=offset[k];e<offset[k+1];++e) {
            int t=term[3*e];
            auto row=x+t*stride;
            auto g=grad+t*stride;
            auto a=std::ptrdiff_t(term[3*e+1])*columns;
            auto b=std::ptrdiff_t(term[3*e+2])*columns;
            double v=-h*coeff[e]/(2<<t);
            for (int j=0;j<columns;++j) {
                g[a+j]+=v*row[b+j];
                g[b+j]+=v*row[a+j];
            }
        }
    }
    return total;
}
