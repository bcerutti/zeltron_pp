##################################
Contributing to Zeltron++
##################################

------------------------------
General guidelines
------------------------------

If you wish to contribute to Zeltron++, please follow the guidelines listed below:

* No AI-only generated code will be accepted.
* Follow the existing coding style and overall structure of the code.
* Use meaningful variable and function names.
* Comment your code thoroughly.
* Avoid the use of templates and preprocessor directives if possible.

.. note::
   Always keep in mind that this code was written **by physicists for physicists** and **by human beings for human beings**. Please keep it that way!

------------------------------
How to add a new setup
------------------------------

This section provides specific guidelines on how to add a new setup to Zeltron++.

1. The starting point is to identify the closest existing setup that resembles the new one you want to add.
2. Then make a copy of it by creating new setup files ``{newsetup_name}.hpp`` and ``{newsetup_name}.cpp`` in the ``src/setups`` directory.
3. Add the new header file to the list in the ``all_setups.hpp`` header file:

.. code-block:: cpp

  #include "setups/{newsetup_name}.hpp"

4. Update the ``src/CMakeLists.txt`` file by including the following lines:

.. code-block:: text

  PUBLIC ${CMAKE_CURRENT_LIST_DIR}/setups/{newsetup_name}.hpp
  PUBLIC ${CMAKE_CURRENT_LIST_DIR}/setups/{newsetup_name}.cpp

5. Add the new setup object in the function ``PIC::generate_setup`` if PIC setup or ``GRPIC::generate_setup`` if GRPIC setup.
6. Finally, implement the new setup class by following the structure and conventions of the existing setups (see general guidelines above).



