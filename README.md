# Repository Coverage

[Full report](https://htmlpreview.github.io/?https://github.com/chrab/astrolinedata/blob/python-coverage-comment-action-data/htmlcov/index.html)

| Name                                       |    Stmts |     Miss |   Branch |   BrPart |   Cover |   Missing |
|------------------------------------------- | -------: | -------: | -------: | -------: | ------: | --------: |
| src/astrolinedata/\_version.py             |        5 |        2 |        0 |        0 |     60% |       7-8 |
| src/astrolinedata/api.py                   |      387 |       31 |      160 |       15 |     91% |168-170, 226, 414, 422, 586, 588, 609, 614, 629-\>634, 636, 707-709, 749, 781, 813, 838-845, 955, 967-\>969, 1003-1005, 1179, 1241 |
| src/astrolinedata/backends/\_\_init\_\_.py |       17 |        2 |        0 |        0 |     88% |     79-80 |
| src/astrolinedata/backends/base.py         |      184 |        8 |       64 |        2 |     95% |387, 743, 746-748, 772-774 |
| src/astrolinedata/backends/catbackend.py   |      178 |       10 |       56 |        8 |     92% |103, 108, 153, 252, 317, 354, 359, 402-\>400, 406-407, 415 |
| src/astrolinedata/backends/cdms.py         |       90 |       10 |       32 |        4 |     87% |73-\>75, 99, 115-116, 167-169, 172, 196-199 |
| src/astrolinedata/backends/chianti.py      |      321 |       45 |       90 |        3 |     85% |389-390, 444, 502-\>505, 539-561, 569-570, 601-624, 777-\>779, 922-923 |
| src/astrolinedata/backends/emaa.py         |      405 |       43 |      126 |       24 |     87% |166, 177, 179, 276, 326-327, 357, 361-\>364, 395-401, 438-439, 497-498, 534, 564, 567, 571-574, 622-\>625, 628-629, 653, 670-\>675, 673-674, 686, 694, 705-707, 709, 788, 798-\>796, 837, 840-\>845, 852, 869-\>864, 882-883, 890-891, 910-\>902 |
| src/astrolinedata/backends/exomol.py       |      596 |       58 |      212 |       24 |     89% |159, 172, 253, 259, 350-\>353, 353-\>356, 385, 397, 474, 486-\>489, 568-570, 580-\>576, 766-767, 793-794, 796, 894, 941-943, 1008-1009, 1068-1075, 1078-\>1109, 1111, 1147-1148, 1151-1152, 1166-1167, 1174-1179, 1215-1217, 1218-\>1224, 1271-\>1286, 1299-1300, 1368, 1375, 1394-\>1396, 1414, 1421, 1438-1440, 1517, 1522-1524, 1537-1541 |
| src/astrolinedata/backends/hitran.py       |      314 |       59 |       98 |       14 |     79% |121-122, 166-167, 173-175, 178-\>182, 180-\>182, 251, 256-260, 360, 487-488, 490, 500-503, 540-541, 554, 560-561, 628, 641, 645, 714-\>727, 718, 729-736, 745-746, 783-807, 822, 829 |
| src/astrolinedata/backends/lamda.py        |      276 |       26 |       86 |        9 |     90% |172-173, 205, 208-209, 278-282, 314-316, 422, 428, 445-\>447, 530, 580, 587-590, 607, 616, 625-626, 632-633, 652-\>646 |
| src/astrolinedata/backends/nlte.py         |      134 |        5 |       46 |        5 |     94% |250-251, 265-\>268, 271, 273, 287 |
| src/astrolinedata/cli.py                   |      336 |      117 |      100 |       13 |     59% |57-58, 65, 68-72, 75-83, 90-92, 94-96, 104-111, 121-141, 169-178, 183-204, 213-228, 265, 272-281, 291-292, 297-304, 320, 334-335, 346-348, 353-364, 611-613, 615, 624-626 |
| src/astrolinedata/config.py                |      117 |        3 |       48 |        3 |     96% |365, 407, 417 |
| src/astrolinedata/formats/fits.py          |      479 |       11 |      134 |       12 |     96% |250, 332, 338, 344, 455-456, 502-\>506, 506-\>512, 508, 534, 546, 748, 1048, 1121-\>1133 |
| src/astrolinedata/formats/par.py           |      174 |        8 |       70 |        8 |     93% |182, 190, 405, 430, 463-\>465, 468-\>470, 472-473, 527, 529 |
| src/astrolinedata/formats/pf.py            |       36 |        4 |       14 |        4 |     84% |66, 68, 104, 143 |
| src/astrolinedata/log.py                   |      131 |       12 |       26 |        0 |     91% |88, 92, 96, 111-113, 155-156, 252-253, 264-265 |
| src/astrolinedata/net.py                   |       65 |       22 |       10 |        3 |     67% |56-\>59, 95-101, 125-130, 153-159, 197-\>199, 203-204 |
| src/astrolinedata/species.py               |      227 |       16 |       92 |        9 |     91% |137-143, 211, 220, 464, 529, 541, 545, 556, 561, 572 |
| src/astrolinedata/spectro/catfile.py       |      113 |        7 |       44 |        7 |     91% |128, 155, 235, 247, 251, 260, 273 |
| src/astrolinedata/spectro/names.py         |       65 |        5 |       26 |        3 |     91% |122, 137, 144-145, 147 |
| **TOTAL**                                  | **4760** |  **504** | **1560** |  **170** | **88%** |           |

6 files skipped due to complete coverage.


## Setup coverage badge

Below are examples of the badges you can use in your main branch `README` file.

### Direct image

[![Coverage badge](https://raw.githubusercontent.com/chrab/astrolinedata/python-coverage-comment-action-data/badge.svg)](https://htmlpreview.github.io/?https://github.com/chrab/astrolinedata/blob/python-coverage-comment-action-data/htmlcov/index.html)

This is the one to use if your repository is private or if you don't want to customize anything.

### [Shields.io](https://shields.io) Json Endpoint

[![Coverage badge](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/chrab/astrolinedata/python-coverage-comment-action-data/endpoint.json)](https://htmlpreview.github.io/?https://github.com/chrab/astrolinedata/blob/python-coverage-comment-action-data/htmlcov/index.html)

Using this one will allow you to [customize](https://shields.io/endpoint) the look of your badge.
It won't work with private repositories. It won't be refreshed more than once per five minutes.

### [Shields.io](https://shields.io) Dynamic Badge

[![Coverage badge](https://img.shields.io/badge/dynamic/json?color=brightgreen&label=coverage&query=%24.message&url=https%3A%2F%2Fraw.githubusercontent.com%2Fchrab%2Fastrolinedata%2Fpython-coverage-comment-action-data%2Fendpoint.json)](https://htmlpreview.github.io/?https://github.com/chrab/astrolinedata/blob/python-coverage-comment-action-data/htmlcov/index.html)

This one will always be the same color. It won't work for private repos. I'm not even sure why we included it.

## What is that?

This branch is part of the
[python-coverage-comment-action](https://github.com/marketplace/actions/python-coverage-comment)
GitHub Action. All the files in this branch are automatically generated and may be
overwritten at any moment.