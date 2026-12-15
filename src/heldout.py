"""Predicates that keep reserved and trial stars out of discovery calibration."""


def development_stars(scored, values):
    return [j for j in scored if values['role'][j] == 0 and not values['reserved'][j]
            and j not in values['trials']]
