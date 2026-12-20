# An unknown real quadratic temperature coefficient cannot mask the fifth-harmonic split

Author self-check, ideal periodic resistor-ring heating, not an instrument claim. The [baseline exact third/fifth-harmonic example](../electrothermal-third-fifth-homometry/README.md) has two binary resistance patterns S,T with identical linear and complete third-harmonic data, and an all-frequency fifth-harmonic split under purely linear resistance-vs-temperature law. Here the quadratic temperature term is unknown and free, but must be **the same real material coefficient** in the two patterns. This gives a phase-sensitive single-frequency discrimination statement under that nuisance.

Use the same known thermal coupling and reference resistances b+dχ, and suppose relative resistance is 1+α θ+β θ²+O(θ³), α≠0, β arbitrary real common. The thermal coefficients through order four are unchanged (the β term first enters the Joule source at drive order six). Voltage V5 acquires the additional term β sum_j r_j (G2 r)_j², where G2=(A+2Cs I)^(-1). By the baseline triple-count identity the mixed-minus-control contrast is

    ΔV5(s) = (d³/κ²) [α² H(x,y)+β H(x,x)],
    H(x,y)=−(x+y)/(x y (x²−3)(y²−3)),
    x=2+(h+2Cs)/κ, y=2+(h+4Cs)/κ.

For s=iω, ω>0, put x=a+i t,y=a+2i t, a=2+h/κ>2, t=2Cω/κ>0. The phase ratio

    R=H(x,y)/H(x,x) = ((x+y)(x²−3))/(2 y(y²−3))

has strictly negative imaginary part. Multiply numerator by the conjugate denominator: its imaginary part is

    −2 a t [(5a²−3)(a²−3)+(23a²−21)t²+28 t⁴],

which is negative for the entire physically allowed real a,t range. Thus no choice of common **real** β can cancel the full complex contrast at any positive driving frequency. A phase-sensitive component after dividing by H(x,x) isolates α² Im R independently of β. With α,d,thermal constants in the specified model, the magnitude minimized over all real β obeys the exact bound

    inf_β |ΔV5(iω)| = (|d|³/κ²) α² |H(x,x)| |Im R|.

The equality uses β=−α² Re R for the given frequency. At s=0 R=1, so a common β=−α² can cancel the steady-limit witness; using a genuine complex harmonic matters. This cannot be extrapolated to site-dependent or specimen-dependent β, frequency-dependent complex thermal feedback, other contact nonlinearities, or uncontrolled waveform and readout phases. The coefficient multiplies the fifth power of drive amplitude, so nonzero in theory is not a guarantee of practical detection.

Run `python3 check.py | cmp - replay.txt`. Checks the phase numerator identity with exact Gaussian fractions and illustrative valid thermal settings.
