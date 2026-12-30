# A small uniform saving beyond ten million

These savings apply to the intermediate comparison. [CONTINUATION.md](CONTINUATION.md) replaces the **entire** constant tail price for the final bound. Do not add these savings to the new one.

The option `--long-sieve` in the main verifier changes just the last term of the tail estimate. Its only finite input is an elementary sieve through $10^8$. The directed comparison, old deficit allowances, balance caps and matrices remain those built with the coarser estimate in Section 14 of the paper. A final deduction pays the difference of the two valid upper bounds.

Let $p_j$ be the $j$-th prime, $N_0=\pi(10^7)=664579$. We use
$$
                       p_j-1\ge15j\qquad (j>N_0).
$$
The segmented odd sieve in [tail.py](proofs/tail.py) checks this through $10^8$, with least integer slack 31,318. Let $N_1=\pi(10^8)=5761455$. The sieve also checks
$$
  \sum_{p\le10^8}\lfloor\log_2p\rfloor=141507824,\qquad
  0.693\cdot141507824>1.11(15N_1+1).
$$
Each further prime adds at least $26\cdot0.693>15\cdot1.11$ to the lower bound on the sum of natural logarithms. Hence Chebyshev's function satisfies
$\psi(p_j)\ge\sum_{p\le p_j}\log p>1.11(15j+1)$ for $j>N_1$. The elementary upper estimate $\psi(x)<1.11x$ for $x\ge10^7$ in Section 14 proves the rest. The assertion uses the same exact logarithm bounds and factorial identity from the original verification.

For $c=1000/489$ and $\delta=511/1000$, write $B$ for the upper cubic envelope after the first $N_0$ primes. The third moment of the subsequent product before $p_j$ is at most
$$
 \prod_{N_0<i<j}\left(1+\frac{7.001c}{15i}\right)
         \le (j/N_0)^{7.001c/15}.
$$
The scalar cost at $p_j$ is bounded by $4cB(j/N_0)^{7.001c/15}/(27\delta^2(15j)^3)$. Integrating this decreasing majorant from $N_0$ gives
$$
              \frac{4cB}{27\delta^2\cdot225(30-7.001c)N_0^2}.
$$
Thus the earlier expression for this term can be multiplied by $169(26-7.001c)/(225(30-7.001c))$, about $0.55954$. The verifier uses the rational factor. Each finite method computes its own envelope.

In the old normalization the saving is multiplied by $1+h/Q\ge1$. Discard the nonnegative part with $h$. Apply the remainder in the integrated comparison only, keeping the original and hence still valid balance constraints. This last operation leaves every verified pivot and degree price unchanged.


## A longer product for the main comparison

The preceding $15j$ bound is used by the restricted comparison in [HEIGHT.md](HEIGHT.md). For the main comparison we use the option `--extended-sieve`. This follows the third-moment bound prime by prime beyond ten million, then uses a stronger linear estimate only for the infinite remainder.

Let $N_2=\pi(4\cdot10^8)=21336326$. The segmented sieve checks
$$
 \sum_{p\le4\cdot10^8}\lfloor\log_2 p\rfloor=566892726,\qquad
 0.693\cdot566892726>1.11(16.5 N_2+1).
$$
Each later prime adds at least $28\cdot0.693>16.5\cdot1.11$ in natural logarithms. The same factorial bound gives $p_j-1\ge16.5 j$ for $j>N_2$.

Starting at $T=0$ and $R=1$ at index $N_0$, perform in order at $N_0<j\le N_2$
$$
 \begin{aligned}
      T&\leftarrow T+\frac{R}{(p_j-1)^3},\\
      R&\leftarrow R\left(1+\frac{c(7p_j^2-2p_j+1)}{(p_j-1)^3}\right).
 \end{aligned}
$$
Both assignments round up on the grid $2^{-112}$. The first uses the multiplier **before** the new prime, and the second bounds the increased moment product. The resulting upper expression, with $a=33/2$ and $m=7.001c$, is
$$
         \frac{4cB}{27\delta^2}
           \left(T+\frac{R}{a^2(2a-m)N_2^2}\right).
$$
Compared to the original term in Section 14 this has ratio at most $0.4498969105879438$. All later multipliers are independent of the product in the envelope at $N_0$. The cubic inequality applies separately at each new prime. Thus the same rational ratio is valid on each of the two independently computed envelopes. The code checks an upper bound on the ratio and uses its exact value, never the displayed decimal.
