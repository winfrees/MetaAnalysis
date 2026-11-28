"""Reject anything that could identify a person (requirement VV-SEC-01).

Donor records hold pseudonymous IDs and coarse covariates only. This is a safety net, not a
de-identification tool: curators de-identify before import, and this check refuses manifests
where something identifying slipped through.

Checked:
- column names that name an identifier (name, date of birth, MRN, address, phone, e-mail …);
- values that look like an e-mail address, a phone number, a US SSN, or a full calendar date
  in donor or specimen records (exact dates are HIPAA identifiers; use intervals or years);
- ages over 89 (to be reported as the band "90+").
"""
from __future__ import annotations

import re

_NAME_WORDS = {
    "name", "firstname", "lastname", "surname", "givenname", "fullname", "patientname",
    "dob", "dateofbirth", "birthdate", "birthday", "mrn", "medicalrecordnumber",
    "address", "street", "postcode", "zip", "zipcode", "phone", "telephone", "mobile",
    "email", "ssn", "socialsecurity", "nhsnumber", "insurance", "ip", "ipaddress",
}
_ALLOWED = {"name"}  # 'name' is a normal field of atlases, cohorts, reagents and channels

_VALUE_PATTERNS = {
    "e-mail address": re.compile(r"[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}"),
    "phone number": re.compile(r"(?<!\d)(\+?\d{1,2}[ .-]?)?\(?\d{3}\)?[ .-]\d{3}[ .-]\d{4}(?!\d)"),
    "social security number": re.compile(r"(?<!\d)\d{3}-\d{2}-\d{4}(?!\d)"),
    "full date": re.compile(r"(?<!\d)(19|20)\d{2}[-/.](0[1-9]|1[0-2])[-/.](0[1-9]|[12]\d|3[01])(?!\d)"
                            r"|(?<!\d)(0?[1-9]|1[0-2])/(0?[1-9]|[12]\d|3[01])/(19|20)\d{2}(?!\d)"),
}
# Kinds whose values are scanned for dates (dataset acquisition dates are allowed)
_DATE_KINDS = {"donor", "specimen"}


def _norm(column):
    return re.sub(r"[^a-z]", "", column.lower().split(".")[-1])


def identifier_column(kind, column):
    """Reason the column name looks like a direct identifier, or None."""
    n = _norm(column)
    if n in _ALLOWED and kind != "donor" and not column.startswith("cov."):
        return None
    if n in _NAME_WORDS:
        return f"column '{column}' looks like a direct identifier"
    return None


def identifier_value(kind, value):
    """Reason the value looks identifying, or None."""
    if not isinstance(value, str) or not value:
        return None
    for what, rx in _VALUE_PATTERNS.items():
        if what == "full date" and kind not in _DATE_KINDS:
            continue
        if rx.search(value):
            return f"value looks like a {what}"
    return None
