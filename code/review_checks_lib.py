"""Conjecture 290: the small statistics shared by review_checks.py and replay_numbers.py.
Wilson score limits for one proportion and Newcombe's interval for a difference of two proportions.
ARCHIVE holds the archives' own names, which appear as submitter for runs routed through them and are not institutions.
"""
from math import sqrt

ARCHIVE = {"NCBI", "EBI", "NGDC", "GEO", "DDBJ", ""}


def wilson(k, n, z=1.959964):
    p = k / n
    den = 1 + z * z / n
    mid = (p + z * z / (2 * n)) / den
    half = z * sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return mid - half, mid + half


def newcombe(k1, n1, k2, n2):
    p1, p2 = k1 / n1, k2 / n2
    l1, u1 = wilson(k1, n1)
    l2, u2 = wilson(k2, n2)
    d = p1 - p2
    return d, d - sqrt((p1 - l1) ** 2 + (u2 - p2) ** 2), d + sqrt((u1 - p1) ** 2 + (p2 - l2) ** 2)
