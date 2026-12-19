# Statistical link and connector screening

Run the [synthetic two-lane case](../examples/linkmargin.json) with

```sh
python -m emlab linkmargin examples/linkmargin.json -o runs/linkmargin
```

USB-C mode checks both directions of explicitly mapped normal and flipped paths at 5 or 10 Gbps. Use NRZ for arbitrary named lanes. The four one-based ports in each order are near positive, near negative, far positive and far negative. Use equal real port references across each selected group. Each optional aggressor pair specifies two fixed driven ports on the same network for both directions. The direction determines whether the coupling path is near or far end. Unselected ports stay matched.

The report checks Nyquist insertion loss, worst sampled input return loss and differential-to-common transmission through Nyquist. Insertion and return losses are positive dB and conversion is signed dB. The fourth check compares statistical margin against a minimum. Negative slack indicates a violation. The sample limits are illustrative. This engineering screen implements neither USB-IF compliance testing nor normative IEEE Ethernet COM. It omits fixtures, protocol masks, active transmitter tests, jitter, training and package reference equalization.

The solver builds isolated NRZ pulses on a 256 UI periodic grid at 32 samples per UI. Each path includes the same Gaussian transmitter edge and level in volts. Include DC and sample the sweep finely enough to resolve channel phase and avoid delay aliasing. The solver interpolates complex data after removing estimated delay and truncates above the available bandwidth. Check sensitivity to frequency resolution and bandwidth. Verify port polarity and delay before interpreting the largest positive cursor.

At each phase the solver combines residual ISI and independent aggressor taps, enumerates the strongest eight signs and approximates the rest by equivalent Gaussian variance with the supplied noise. Bisection finds the decision amplitude giving the target one-sided tail probability. Margin is twenty times the base-ten logarithm of cursor amplitude divided by that amplitude. Results use the phase maximizing this ratio. [Tests](../tests/test_linkmargin.py) cover Gaussian and binary interference limits and measured matrix terms from the synthetic network.
