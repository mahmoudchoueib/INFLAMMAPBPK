"""ASUC infliximab clearance study: estimators, synthetic truth models and experiments.

Everything in this package is synthetic. Virtual patients are simulated from models
and compared with published aggregate values only (data/asuc/targets.csv); nothing
is validated against individual patients and nothing is a dosing recommendation.
The pre-registered protocol is docs/asuc/protocol.md.
"""

SYNTHETIC_NOTICE = (
    "SYNTHETIC: simulated virtual patients compared with published aggregate values "
    "only; not validated against patient data; not a dosing recommendation."
)
