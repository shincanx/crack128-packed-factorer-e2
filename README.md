# Crack 128 Big Numbers: Packed Factorer

![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)
![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/shincanx/crack128-packed-factorer-e2/rank.svg)
![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/shincanx/crack128-packed-factorer-e2/reward.svg)

Entry for the make.fun bounty [Crack 128 Big Numbers: Fastest Python Factorer](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb).

`main.py` factors up to 128 integers below 2^62. It batch-strips small
prime factors with chunked primorial GCDs tested against the product of
all inputs, classifies residuals with a Baillie-PSW primality test, then
splits composites with CRT-packed Pollard-Brent walks (several moduli
share one big-integer walk, repacked onto survivors as they split),
with packed Pollard p-1 and Williams p+1 (Lucas V ladder) stages for
the hard residuals that survive a capped first Brent pass.

MIT licensed; see `LICENSE`.
