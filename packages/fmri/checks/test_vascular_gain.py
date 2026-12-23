"""Independent value for the steady gain of the classic vascular example in `fmri`.

The gain of the linearized model is the derivative, at rest, of the steady
signal with respect to a constant drive. At a steady state the vasodilatory
signal is zero, so flow is one plus efficacy times the feedback time constant
times the drive; volume is flow to the power alpha; and deoxyhemoglobin is
volume times E(f) / E0, with E(f) = 1 - (1 - E0)^(1/f). Differentiating these
relations at unit flow and the classic readout at rest gives the gain in closed
form, without the Jacobian or the matrix solve that the QVR example uses.
"""

import math

CLASSIC_GAIN = 0.12738170068792845


def classic_gain(extraction: float, resting_volume: float, stiffness: float, feedback: float, efficacy: float) -> float:
    """Return the steady gain of the classic vascular model in closed form.

    Parameters
    ----------
    extraction : float
        The resting oxygen extraction fraction E0.
    resting_volume : float
        The resting venous volume fraction V0.
    stiffness : float
        Grubb's exponent alpha.
    feedback : float
        The time constant of the flow feedback, in seconds.
    efficacy : float
        The efficacy of the drive on the vasodilatory signal.

    Returns
    -------
    float
        The change in the steady signal per unit of constant drive, at rest.
    """
    flow = efficacy * feedback
    volume = stiffness * flow
    extraction_slope = (1.0 - extraction) * math.log(1.0 - extraction) / extraction
    deoxy = volume + extraction_slope * flow
    k1 = 7.0 * extraction
    k2 = 2.0
    k3 = 2.0 * extraction - 0.2
    return resting_volume * (-k1 * deoxy - k2 * (deoxy - volume) - k3 * volume)


def test_classic_gain() -> None:
    """The closed form agrees with the literal that the QVR example asserts."""
    value = classic_gain(extraction=0.34, resting_volume=0.02, stiffness=0.33, feedback=2.46, efficacy=1.0)
    assert abs(value - CLASSIC_GAIN) < 1e-12
