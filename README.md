# Repository Coverage

[Full report](https://htmlpreview.github.io/?https://github.com/chrab/astrolinedata/blob/python-coverage-comment-action-data/htmlcov/index.html)

| Name                                       |    Stmts |     Miss |   Branch |   BrPart |   Cover |   Missing |
|------------------------------------------- | -------: | -------: | -------: | -------: | ------: | --------: |
| src/astrolinedata/\_version.py             |        5 |        2 |        0 |        0 |     60% |       7-8 |
| src/astrolinedata/api.py                   |      462 |       30 |      188 |       15 |     92% |171-172, 231, 419, 427, 591, 593, 614, 619, 634-\>639, 641, 715-717, 757, 789, 846-853, 1007, 1019-\>1021, 1101, 1233-1235, 1441, 1503 |
| src/astrolinedata/backends/\_\_init\_\_.py |       18 |        2 |        0 |        0 |     89% |     84-85 |
| src/astrolinedata/backends/base.py         |      186 |        8 |       64 |        2 |     95% |387, 761, 764-766, 790-792 |
| src/astrolinedata/backends/basecol.py      |      246 |        6 |       82 |        5 |     97% |82, 145-146, 246, 429, 604-\>608, 656 |
| src/astrolinedata/backends/catbackend.py   |      181 |       10 |       56 |        8 |     92% |103, 108, 153, 252, 317, 354, 359, 406-\>404, 410-411, 419 |
| src/astrolinedata/backends/cdms.py         |       99 |        8 |       34 |        3 |     90% |75-\>77, 115, 131-132, 199, 223-226 |
| src/astrolinedata/backends/chianti.py      |      432 |       47 |      136 |        5 |     88% |443-444, 536, 591, 667-\>670, 696-718, 726-727, 758-781, 883, 1060-\>1062, 1204-1205 |
| src/astrolinedata/backends/emaa.py         |      405 |       43 |      126 |       24 |     87% |166, 177, 179, 276, 326-327, 357, 361-\>364, 395-401, 438-439, 497-498, 534, 564, 567, 571-574, 622-\>625, 628-629, 653, 670-\>675, 673-674, 686, 694, 705-707, 709, 788, 798-\>796, 837, 840-\>845, 852, 869-\>864, 882-883, 890-891, 910-\>902 |
| src/astrolinedata/backends/exomol.py       |      596 |       58 |      212 |       24 |     89% |159, 172, 253, 259, 350-\>353, 353-\>356, 385, 397, 474, 486-\>489, 568-570, 580-\>576, 766-767, 793-794, 796, 894, 941-943, 1008-1009, 1068-1075, 1078-\>1109, 1111, 1147-1148, 1151-1152, 1166-1167, 1174-1179, 1215-1217, 1218-\>1224, 1271-\>1286, 1299-1300, 1368, 1375, 1394-\>1396, 1414, 1421, 1438-1440, 1517, 1522-1524, 1537-1541 |
| src/astrolinedata/backends/hitran.py       |      314 |       59 |       98 |       14 |     79% |121-122, 166-167, 173-175, 178-\>182, 180-\>182, 251, 256-260, 360, 487-488, 490, 500-503, 540-541, 554, 560-561, 628, 641, 645, 714-\>727, 718, 729-736, 745-746, 783-807, 822, 829 |
| src/astrolinedata/backends/lamda.py        |      276 |       26 |       86 |        9 |     90% |172-173, 205, 208-209, 278-282, 314-316, 422, 428, 445-\>447, 530, 580, 587-590, 607, 616, 625-626, 632-633, 652-\>646 |
| src/astrolinedata/backends/nlte.py         |      134 |        5 |       46 |        5 |     94% |250-251, 265-\>268, 271, 273, 287 |
| src/astrolinedata/basecol/client.py        |       69 |        3 |       14 |        1 |     95% | 73-74, 76 |
| src/astrolinedata/basecol/files.py         |       94 |       13 |       32 |        6 |     85% |96, 105-106, 136, 146-\>145, 149-151, 184, 187, 191-192, 210-211 |
| src/astrolinedata/basecol/sets.py          |       61 |        0 |       10 |        1 |     99% | 183-\>185 |
| src/astrolinedata/cli.py                   |      417 |      110 |      126 |       15 |     69% |74, 90-91, 98, 101-105, 108-116, 132-134, 136-138, 148-155, 165-185, 213-222, 229-230, 245-254, 268-283, 347, 354-363, 379-386, 409, 423-424, 435-437, 442-453, 785-787, 789, 798-800 |
| src/astrolinedata/combine.py               |      447 |       36 |      162 |       25 |     90% |158-159, 161, 179-180, 194, 199, 201, 207, 324, 340-341, 355-356, 395-\>397, 410, 413, 450-452, 455, 459, 498, 558, 570-571, 574, 584-585, 591, 616, 669, 717, 728, 731, 838-\>840, 864-\>863, 888-889 |
| src/astrolinedata/config.py                |      121 |        3 |       50 |        3 |     96% |388, 430, 440 |
| src/astrolinedata/formats/fits.py          |      479 |       11 |      134 |       12 |     96% |250, 332, 338, 344, 455-456, 502-\>506, 506-\>512, 508, 534, 546, 748, 1048, 1121-\>1133 |
| src/astrolinedata/formats/par.py           |      174 |        8 |       70 |        8 |     93% |182, 190, 405, 430, 463-\>465, 468-\>470, 472-473, 527, 529 |
| src/astrolinedata/formats/pf.py            |       36 |        4 |       14 |        4 |     84% |66, 68, 104, 143 |
| src/astrolinedata/log.py                   |      131 |       12 |       26 |        0 |     91% |88, 92, 96, 111-113, 155-156, 252-253, 264-265 |
| src/astrolinedata/net.py                   |      101 |       22 |       16 |        3 |     79% |57-\>60, 96-102, 126-131, 185-191, 290-\>292, 296-297 |
| src/astrolinedata/species.py               |      227 |       16 |       92 |        9 |     91% |137-143, 211, 220, 464, 529, 541, 545, 556, 561, 572 |
| src/astrolinedata/spectro/catfile.py       |      116 |        7 |       44 |        7 |     91% |128, 155, 274, 286, 290, 299, 312 |
| src/astrolinedata/spectro/names.py         |       65 |        5 |       26 |        3 |     91% |122, 137, 144-145, 147 |
| **TOTAL**                                  | **6013** |  **554** | **1972** |  **211** | **89%** |           |

8 files skipped due to complete coverage.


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