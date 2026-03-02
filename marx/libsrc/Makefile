# -*- sh -*-

#---------------------------------------------------------------------------
# 1. Choose a C compiler.  It must understand prototypes.
#-----------------------------------------------------------------------------
CC = gcc
CFLAGS = -O2 -g -fPIC
LDFLAGS = 
#-----------------------------------------------------------------------------
# 2. Directory where the various libraries are located.
#-----------------------------------------------------------------------------
PFILEINC = /home/ritika/marx-5.5.3/pfile/src#      pfile.h location
PFILELIB = /home/ritika/marx-5.5.3/pfile/src/objs#      libpfile.a location
JDMATHINC = /home/ritika/marx-5.5.3/jdmath/src#    jdmath.h location
JDMATHLIB = /home/ritika/marx-5.5.3/jdmath/src/objs#    libjdmath.a location
JDFITSINC = /home/ritika/marx-5.5.3/jdfits/src#    jdfits.h location
JDFITSLIB = /home/ritika/marx-5.5.3/jdfits/src/objs#    libjdfits.a location
#-----------------------------------------------------------------------------
# 3. Location where object files are placed (Absolute path)
#-----------------------------------------------------------------------------
OBJDIR = /home/ritika/marx-5.5.3/marx/libsrc/$(ARCH)objs
SRCDIR = /home/ritika/marx-5.5.3/marx/libsrc

#----------------------------------------------------------------------------
# 4. Misc Info
#----------------------------------------------------------------------------
RANLIB = ranlib

INSTALL		= /usr/bin/install -c
INSTALL_DATA	= ${INSTALL} -m 644
HOSTNAME = x86_64-unknown-linux-gnu

#---------------------------------------------------------------------------
# Install information
#---------------------------------------------------------------------------
prefix = /opt/marx/5.5.3
exec_prefix = ${prefix}
datarootdir	= ${prefix}/share
BINDIR		= ${exec_prefix}/bin
DATADIR		= $(datarootdir)/marx/data
PFILEDIR	= $(datarootdir)/marx/pfiles
install_lib_dir = ${exec_prefix}/lib
install_include_dir = ${prefix}/include

EE_DATADIR = $(SRCDIR)/../data/ea-mirror
MARX_DATA_DIR=$(DATADIR)
MARX_PFILE_DIR=$(PFILEDIR)

#---------------------------------------------------------------------------
# Misc comamnds (safe to leave these untouched)
#---------------------------------------------------------------------------
RM = /bin/rm -f
AR_CR = ar cr
RMDIR = /bin/rmdir
SHELL = /bin/sh
#----------------------------------------------------------------------------
# End of user configuration
#----------------------------------------------------------------------------

THIS_LIB = marx
TARGET_LIB = lib$(THIS_LIB).a
TARGET_OBJ_LIB = $(OBJDIR)/$(TARGET_LIB)
INCLUDE_DIRS = -I$(JDMATHINC) -I$(PFILEINC) -I$(JDFITSINC)

EXECDEPS = $(TARGET_OBJ_LIB)
EXECLIBS = -L$(OBJDIR) -l$(THIS_LIB) -L$(JDMATHLIB) -ljdmath \
  -L$(PFILELIB) -lpfile -L$(JDFITSLIB) -ljdfits -lm
EXECINC = -I$(SRCDIR)

OFILES =  acis_fef.o caldb.o detpix.o acis-s.o acis-i.o hrc-s.o hrc-i.o hrc_s_geom.o hrc_i_geom.o data.o detector.o diffract.o photon.o prob.o spectrum.o marxio.o marxerr.o trans.o source.o drake.o reflect.o util.o hrma.o mirror.o eamirror.o grating.o mblur.o wfold.o pixlib.o rdb.o dither.o s-point.o s-gauss.o s-line.o s-beta.o s-rayfile.o s-disk.o s-user.o s-saosac.o s-image.o s-simput.o ffield.o acis_geom.o acis_gain.o aciscontam.o qefuns.o acis_subpix.o hrcblur.o ixocatgs.o ixomirror.o ixoxms.o
OBJS =  $(OBJDIR)/acis_fef.o $(OBJDIR)/caldb.o $(OBJDIR)/detpix.o $(OBJDIR)/acis-s.o $(OBJDIR)/acis-i.o $(OBJDIR)/hrc-s.o $(OBJDIR)/hrc-i.o $(OBJDIR)/hrc_s_geom.o $(OBJDIR)/hrc_i_geom.o $(OBJDIR)/data.o $(OBJDIR)/detector.o $(OBJDIR)/diffract.o $(OBJDIR)/photon.o $(OBJDIR)/prob.o $(OBJDIR)/spectrum.o $(OBJDIR)/marxio.o $(OBJDIR)/marxerr.o $(OBJDIR)/trans.o $(OBJDIR)/source.o $(OBJDIR)/drake.o $(OBJDIR)/reflect.o $(OBJDIR)/util.o $(OBJDIR)/hrma.o $(OBJDIR)/mirror.o $(OBJDIR)/eamirror.o $(OBJDIR)/grating.o $(OBJDIR)/mblur.o $(OBJDIR)/wfold.o $(OBJDIR)/pixlib.o $(OBJDIR)/rdb.o $(OBJDIR)/dither.o $(OBJDIR)/s-point.o $(OBJDIR)/s-gauss.o $(OBJDIR)/s-line.o $(OBJDIR)/s-beta.o $(OBJDIR)/s-rayfile.o $(OBJDIR)/s-disk.o $(OBJDIR)/s-user.o $(OBJDIR)/s-saosac.o $(OBJDIR)/s-image.o $(OBJDIR)/s-simput.o $(OBJDIR)/ffield.o $(OBJDIR)/acis_geom.o $(OBJDIR)/acis_gain.o $(OBJDIR)/aciscontam.o $(OBJDIR)/qefuns.o $(OBJDIR)/acis_subpix.o $(OBJDIR)/hrcblur.o $(OBJDIR)/ixocatgs.o $(OBJDIR)/ixomirror.o $(OBJDIR)/ixoxms.o

OTHER_DEFINES = -DMARX
data_C_FLAGS = -DMARX_DATA_DIR='"$(MARX_DATA_DIR)"'
util_C_FLAGS = -DMARX_PFILE_DIR='"$(MARX_PFILE_DIR)"'
data_O_DEP = Makefile
util_O_DEP = Makefile

CONFIG_H = config.h
ALL_CFLAGS = $(CFLAGS) -Dunix $(OTHER_DEFINES) $(INCLUDE_DIRS)
COMPILE_CMD = $(CC) -c $(ALL_CFLAGS)

all: $(TARGET_OBJ_LIB) $(EE_DATADIR)/mirr-ee.bin
marxlib: $(TARGET_OBJ_LIB)

$(TARGET_OBJ_LIB): $(CONFIG_H) $(OBJDIR) $(OBJS)
	$(RM) $(TARGET_OBJ_LIB)
	cd $(OBJDIR); ar cr $(TARGET_LIB) $(OFILES)
	$(RANLIB) $(TARGET_OBJ_LIB)
$(OBJDIR) :
	-mkdir $(OBJDIR)
$(CONFIG_H) : $(SRCDIR)/sysconf.h
	/bin/cp $(SRCDIR)/sysconf.h $(CONFIG_H)
	-/bin/rm -f $(OBJDIR)/*.o
#---------------------------------------------------------------------------
# Data files
#---------------------------------------------------------------------------
$(EE_DATADIR)/mirr-ee.bin: $(OBJDIR)/fix_ee $(EE_DATADIR)/Mirror_EE.bin
	cd $(EE_DATADIR); $(OBJDIR)/fix_ee
#---------------------------------------------------------------------------
# Intallation rules
#---------------------------------------------------------------------------
install: $(install_lib_dir) $(install_include_dir) all
	@echo installing $(TARGET_LIB) in $(install_lib_dir)
	$(INSTALL_DATA) $(TARGET_OBJ_LIB) $(install_lib_dir)/$(TARGET_LIB)
	$(RANLIB) $(install_lib_dir)/$(TARGET_LIB)
	@echo $(THIS_LIB).h $(install_include_dir)
	$(INSTALL_DATA) $(THIS_LIB).h $(install_include_dir)/$(THIS_LIB).h
$(install_include_dir):
	../autoconf/mkinsdir.sh $(install_include_dir)
$(install_lib_dir):
	../autoconf/mkinsdir.sh $(install_lib_dir)
#---------------------------------------------------------------------------
# Housekeeping
#---------------------------------------------------------------------------
clean:
	-/bin/rm -f $(OBJDIR)/* *~
distclean: clean
	-/bin/rm -rf $(OBJDIR) Makefile sysconf.h
	-/bin/rm $(EE_DATADIR)/mirr-ee.bin
#---------------------------------------------------------------------------
$(SRCDIR)/source.c: $(SRCDIR)/source.def
	touch $(SRCDIR)/source.c
#---------------------------------------------------------------------------
symlinks:
	-/bin/rm -f $(ARCH)objs
	-mkdir -p $(HOME)/sys/$(ARCH)/objs/marx/libsrc
	ln -s $(HOME)/sys/$(ARCH)/objs/marx/libsrc $(ARCH)objs

#---------------------------------------------------------------------------
# Everything else from configure script
#---------------------------------------------------------------------------

$(OBJDIR)/acis_fef.o : $(SRCDIR)/acis_fef.c $(DOT_O_DEPS) $(acis_fef_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(acis_fef_C_FLAGS) $(SRCDIR)/acis_fef.c

$(OBJDIR)/caldb.o : $(SRCDIR)/caldb.c $(DOT_O_DEPS) $(caldb_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(caldb_C_FLAGS) $(SRCDIR)/caldb.c

$(OBJDIR)/detpix.o : $(SRCDIR)/detpix.c $(DOT_O_DEPS) $(detpix_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(detpix_C_FLAGS) $(SRCDIR)/detpix.c

$(OBJDIR)/acis-s.o : $(SRCDIR)/acis-s.c $(DOT_O_DEPS) $(acis-s_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(acis-s_C_FLAGS) $(SRCDIR)/acis-s.c

$(OBJDIR)/acis-i.o : $(SRCDIR)/acis-i.c $(DOT_O_DEPS) $(acis-i_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(acis-i_C_FLAGS) $(SRCDIR)/acis-i.c

$(OBJDIR)/hrc-s.o : $(SRCDIR)/hrc-s.c $(DOT_O_DEPS) $(hrc-s_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(hrc-s_C_FLAGS) $(SRCDIR)/hrc-s.c

$(OBJDIR)/hrc-i.o : $(SRCDIR)/hrc-i.c $(DOT_O_DEPS) $(hrc-i_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(hrc-i_C_FLAGS) $(SRCDIR)/hrc-i.c

$(OBJDIR)/hrc_s_geom.o : $(SRCDIR)/hrc_s_geom.c $(DOT_O_DEPS) $(hrc_s_geom_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(hrc_s_geom_C_FLAGS) $(SRCDIR)/hrc_s_geom.c

$(OBJDIR)/hrc_i_geom.o : $(SRCDIR)/hrc_i_geom.c $(DOT_O_DEPS) $(hrc_i_geom_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(hrc_i_geom_C_FLAGS) $(SRCDIR)/hrc_i_geom.c

$(OBJDIR)/data.o : $(SRCDIR)/data.c $(DOT_O_DEPS) $(data_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(data_C_FLAGS) $(SRCDIR)/data.c

$(OBJDIR)/detector.o : $(SRCDIR)/detector.c $(DOT_O_DEPS) $(detector_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(detector_C_FLAGS) $(SRCDIR)/detector.c

$(OBJDIR)/diffract.o : $(SRCDIR)/diffract.c $(DOT_O_DEPS) $(diffract_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(diffract_C_FLAGS) $(SRCDIR)/diffract.c

$(OBJDIR)/photon.o : $(SRCDIR)/photon.c $(DOT_O_DEPS) $(photon_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(photon_C_FLAGS) $(SRCDIR)/photon.c

$(OBJDIR)/prob.o : $(SRCDIR)/prob.c $(DOT_O_DEPS) $(prob_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(prob_C_FLAGS) $(SRCDIR)/prob.c

$(OBJDIR)/spectrum.o : $(SRCDIR)/spectrum.c $(DOT_O_DEPS) $(spectrum_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(spectrum_C_FLAGS) $(SRCDIR)/spectrum.c

$(OBJDIR)/marxio.o : $(SRCDIR)/marxio.c $(DOT_O_DEPS) $(marxio_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(marxio_C_FLAGS) $(SRCDIR)/marxio.c

$(OBJDIR)/marxerr.o : $(SRCDIR)/marxerr.c $(DOT_O_DEPS) $(marxerr_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(marxerr_C_FLAGS) $(SRCDIR)/marxerr.c

$(OBJDIR)/trans.o : $(SRCDIR)/trans.c $(DOT_O_DEPS) $(trans_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(trans_C_FLAGS) $(SRCDIR)/trans.c

$(OBJDIR)/source.o : $(SRCDIR)/source.c $(DOT_O_DEPS) $(source_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(source_C_FLAGS) $(SRCDIR)/source.c

$(OBJDIR)/drake.o : $(SRCDIR)/drake.c $(DOT_O_DEPS) $(drake_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(drake_C_FLAGS) $(SRCDIR)/drake.c

$(OBJDIR)/reflect.o : $(SRCDIR)/reflect.c $(DOT_O_DEPS) $(reflect_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(reflect_C_FLAGS) $(SRCDIR)/reflect.c

$(OBJDIR)/util.o : $(SRCDIR)/util.c $(DOT_O_DEPS) $(util_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(util_C_FLAGS) $(SRCDIR)/util.c

$(OBJDIR)/hrma.o : $(SRCDIR)/hrma.c $(DOT_O_DEPS) $(hrma_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(hrma_C_FLAGS) $(SRCDIR)/hrma.c

$(OBJDIR)/mirror.o : $(SRCDIR)/mirror.c $(DOT_O_DEPS) $(mirror_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(mirror_C_FLAGS) $(SRCDIR)/mirror.c

$(OBJDIR)/eamirror.o : $(SRCDIR)/eamirror.c $(DOT_O_DEPS) $(eamirror_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(eamirror_C_FLAGS) $(SRCDIR)/eamirror.c

$(OBJDIR)/grating.o : $(SRCDIR)/grating.c $(DOT_O_DEPS) $(grating_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(grating_C_FLAGS) $(SRCDIR)/grating.c

$(OBJDIR)/mblur.o : $(SRCDIR)/mblur.c $(DOT_O_DEPS) $(mblur_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(mblur_C_FLAGS) $(SRCDIR)/mblur.c

$(OBJDIR)/wfold.o : $(SRCDIR)/wfold.c $(DOT_O_DEPS) $(wfold_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(wfold_C_FLAGS) $(SRCDIR)/wfold.c

$(OBJDIR)/pixlib.o : $(SRCDIR)/pixlib.c $(DOT_O_DEPS) $(pixlib_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(pixlib_C_FLAGS) $(SRCDIR)/pixlib.c

$(OBJDIR)/rdb.o : $(SRCDIR)/rdb.c $(DOT_O_DEPS) $(rdb_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(rdb_C_FLAGS) $(SRCDIR)/rdb.c

$(OBJDIR)/dither.o : $(SRCDIR)/dither.c $(DOT_O_DEPS) $(dither_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(dither_C_FLAGS) $(SRCDIR)/dither.c

$(OBJDIR)/s-point.o : $(SRCDIR)/s-point.c $(DOT_O_DEPS) $(s-point_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(s-point_C_FLAGS) $(SRCDIR)/s-point.c

$(OBJDIR)/s-gauss.o : $(SRCDIR)/s-gauss.c $(DOT_O_DEPS) $(s-gauss_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(s-gauss_C_FLAGS) $(SRCDIR)/s-gauss.c

$(OBJDIR)/s-line.o : $(SRCDIR)/s-line.c $(DOT_O_DEPS) $(s-line_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(s-line_C_FLAGS) $(SRCDIR)/s-line.c

$(OBJDIR)/s-beta.o : $(SRCDIR)/s-beta.c $(DOT_O_DEPS) $(s-beta_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(s-beta_C_FLAGS) $(SRCDIR)/s-beta.c

$(OBJDIR)/s-rayfile.o : $(SRCDIR)/s-rayfile.c $(DOT_O_DEPS) $(s-rayfile_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(s-rayfile_C_FLAGS) $(SRCDIR)/s-rayfile.c

$(OBJDIR)/s-disk.o : $(SRCDIR)/s-disk.c $(DOT_O_DEPS) $(s-disk_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(s-disk_C_FLAGS) $(SRCDIR)/s-disk.c

$(OBJDIR)/s-user.o : $(SRCDIR)/s-user.c $(DOT_O_DEPS) $(s-user_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(s-user_C_FLAGS) $(SRCDIR)/s-user.c

$(OBJDIR)/s-saosac.o : $(SRCDIR)/s-saosac.c $(DOT_O_DEPS) $(s-saosac_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(s-saosac_C_FLAGS) $(SRCDIR)/s-saosac.c

$(OBJDIR)/s-image.o : $(SRCDIR)/s-image.c $(DOT_O_DEPS) $(s-image_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(s-image_C_FLAGS) $(SRCDIR)/s-image.c

$(OBJDIR)/s-simput.o : $(SRCDIR)/s-simput.c $(DOT_O_DEPS) $(s-simput_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(s-simput_C_FLAGS) $(SRCDIR)/s-simput.c

$(OBJDIR)/ffield.o : $(SRCDIR)/ffield.c $(DOT_O_DEPS) $(ffield_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(ffield_C_FLAGS) $(SRCDIR)/ffield.c

$(OBJDIR)/acis_geom.o : $(SRCDIR)/acis_geom.c $(DOT_O_DEPS) $(acis_geom_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(acis_geom_C_FLAGS) $(SRCDIR)/acis_geom.c

$(OBJDIR)/acis_gain.o : $(SRCDIR)/acis_gain.c $(DOT_O_DEPS) $(acis_gain_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(acis_gain_C_FLAGS) $(SRCDIR)/acis_gain.c

$(OBJDIR)/aciscontam.o : $(SRCDIR)/aciscontam.c $(DOT_O_DEPS) $(aciscontam_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(aciscontam_C_FLAGS) $(SRCDIR)/aciscontam.c

$(OBJDIR)/qefuns.o : $(SRCDIR)/qefuns.c $(DOT_O_DEPS) $(qefuns_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(qefuns_C_FLAGS) $(SRCDIR)/qefuns.c

$(OBJDIR)/acis_subpix.o : $(SRCDIR)/acis_subpix.c $(DOT_O_DEPS) $(acis_subpix_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(acis_subpix_C_FLAGS) $(SRCDIR)/acis_subpix.c

$(OBJDIR)/hrcblur.o : $(SRCDIR)/hrcblur.c $(DOT_O_DEPS) $(hrcblur_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(hrcblur_C_FLAGS) $(SRCDIR)/hrcblur.c

$(OBJDIR)/ixocatgs.o : $(SRCDIR)/ixocatgs.c $(DOT_O_DEPS) $(ixocatgs_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(ixocatgs_C_FLAGS) $(SRCDIR)/ixocatgs.c

$(OBJDIR)/ixomirror.o : $(SRCDIR)/ixomirror.c $(DOT_O_DEPS) $(ixomirror_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(ixomirror_C_FLAGS) $(SRCDIR)/ixomirror.c

$(OBJDIR)/ixoxms.o : $(SRCDIR)/ixoxms.c $(DOT_O_DEPS) $(ixoxms_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(ixoxms_C_FLAGS) $(SRCDIR)/ixoxms.c

fix_ee : $(OBJDIR)/fix_ee
	@echo fix_ee created in $(OBJDIR)
$(OBJDIR)/fix_ee : $(OBJDIR)/fix_ee.o $(fix_ee_DEPS) $(EXECDEPS)
	$(CC) -o $(OBJDIR)/fix_ee $(LDFLAGS) $(OBJDIR)/fix_ee.o $(fix_ee_LIBS) $(EXECLIBS)
$(OBJDIR)/fix_ee.o : $(SRCDIR)/fix_ee.c $(DOT_O_DEPS) $(fix_ee_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(fix_ee_INC) $(EXECINC) $(SRCDIR)/fix_ee.c

dump_ee : $(OBJDIR)/dump_ee
	@echo dump_ee created in $(OBJDIR)
$(OBJDIR)/dump_ee : $(OBJDIR)/dump_ee.o $(dump_ee_DEPS) $(EXECDEPS)
	$(CC) -o $(OBJDIR)/dump_ee $(LDFLAGS) $(OBJDIR)/dump_ee.o $(dump_ee_LIBS) $(EXECLIBS)
$(OBJDIR)/dump_ee.o : $(SRCDIR)/dump_ee.c $(DOT_O_DEPS) $(dump_ee_O_DEP)
	cd $(OBJDIR) && $(COMPILE_CMD) $(dump_ee_INC) $(EXECINC) $(SRCDIR)/dump_ee.c

