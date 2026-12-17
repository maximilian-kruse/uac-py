"""uacpy: a framework for universal atrial coordinates."""

from beartype import BeartypeConf
from beartype.claw import beartype_this_package

# PEP 484 numeric tower: accept `int` wherever `float` is annotated (e.g. `0` in a position list).
beartype_this_package(conf=BeartypeConf(is_pep484_tower=True))
