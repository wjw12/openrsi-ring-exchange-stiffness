"""Couplings (J, J', J'', Jc) in units of J."""
POINTS = {'NN': (1., 0., 0., 0.),
          'A': (1., .011, .011, .22),
          'B': (1., .021, .021, .42),
          'C': (1., .10, .04, .41)}

# Parts of the couplings, to see what makes the clusters differ (ed.py parts)
PARTS = {'ring only': (1., 0., 0., .42),
         "J' and J'' only": (1., .10, .04, 0.)}
