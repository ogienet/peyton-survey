"""The widest glows on the list: place and size of the field (degrees, arcminutes), points on the glow, likely home galaxy (name, right ascension, declination, redshift), join: gaps in arcminutes that are closed when pieces are put together."""
WIDE=[
 dict(no=30,key='w3',ra=113.56,dec=23.1,size=64,seeds=[(113.45, 23.03), (113.7, 23.22)],home=('UGC 3911', 113.529801, 23.094488, 0.029447),join=0),
 dict(no=31,key='w49',ra=357.99,dec=14.75,size=46,seeds=[(358.07, 14.8), (357.9, 14.68)],home=('WISEA J235159.08+144504.0', 357.996203, 14.751128, 0.046568),join=0),
 dict(no=32,key='w72',ra=271.9,dec=56.5,size=48,seeds=[(271.95, 56.71), (271.82, 56.35)],home=('WISEA J180737.77+563151.4', 271.907397, 56.53097, 0.059334),join=5),
 dict(no=33,key='w40',ra=69.7,dec=9.96,size=58,seeds=[(69.62, 10.08), (69.78, 9.82)],home=('IC 383', 69.741772, 9.892551, 0.026979),join=3),
 dict(no=34,key='w109',ra=330.69,dec=11.91,size=36,seeds=[(330.72, 11.955), (330.73, 11.87)],home=('WISEA J220258.13+115620.0', 330.742213, 11.938892, 0.107139),join=0),
 dict(no=35,key='w52',ra=73.87,dec=59.78,size=42,seeds=[(73.86, 59.76), (73.93, 59.81)],home=('WISEA J045534.98+594701.4', 73.895753, 59.783733, 0.115783),join=0),
 dict(no=36,key='w75',ra=261.85,dec=58.6,size=46,seeds=[(261.85, 58.7), (261.86, 58.52)],home=('IC 1259', 261.861696, 58.516759, 0.027846),join=1.5),
 dict(no=37,key='w135',ra=25.23,dec=42.83,size=40,seeds=[(25.24, 42.82)],home=('V Zw 87', 25.182028, 42.880633, 0.051192),join=0)]
# others reported these before us; they test the method
KNOWN=[
 dict(no='K1',key='w87',ra=125.8,dec=3.45,size=52,seeds=[(125.88, 3.6), (125.8, 3.42), (125.75, 3.3)],home=('WISEA J082312.94+033301.5', 125.803958, 3.550434, 0.0897),join=2),
 dict(no='K2',key='w27',ra=221.84,dec=1.97,size=46,seeds=[(221.86, 1.96)],home=('CGCG 020-018', 221.864739, 1.978568, 0.033443),join=0),
 dict(no='K3',key='w128',ra=219.66,dec=46.69,size=44,seeds=[(219.68, 46.69)],home=('NGC 5717', 219.657087, 46.66311, 0.036892),join=0)]
